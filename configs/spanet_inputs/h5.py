import os
from enum import Enum
from collections import defaultdict

import numba
import vector
vector.register_awkward()
vector.register_numba()

import numpy as np
import awkward as ak
import h5py

from omegaconf import OmegaConf

# Inherited from https://github.com/Alexanders101/SPANet/blob/master/spanet/dataset/types.py
class SpecialKey(str, Enum):
    Mask = "MASK"
    Event = "EVENT"
    Inputs = "INPUTS"
    Targets = "TARGETS"
    Particle = "PARTICLE"
    Regressions = "REGRESSIONS"
    Permutations = "PERMUTATIONS"
    Classifications = "CLASSIFICATIONS"
    Embeddings = "EMBEDDINGS"
    Weights = "WEIGHTS"

class H5Dataset:
    def __init__(self, input_file, output_file, cfg, fully_matched=False, shuffle=True, reweigh=False, entrystop=None, has_data=False,
                 fold=None):
        # Load several input files into a list
        if type(input_file) == str:
            self.input_files = [input_file]
        elif type(input_file) == list:
            self.input_files = input_file
        else:
            raise ValueError(f"Input file {input_file} should be a string or a list of strings.")
        self.output_file = output_file
        self.cfg = cfg
        self.fully_matched = fully_matched
        self.shuffle = shuffle
        self.reweigh = reweigh
        self.entrystop = entrystop
        self.has_data = has_data
        self.fold = fold

        self.sample_dict = defaultdict(dict)

        self.load_config()
        if self.fold is not None:
            # k-fold training (cfg "folds", spanet_training.N_FOLDS): train = event % n != fold, test = fold
            if self.n_folds < 2:
                raise ValueError("--fold needs a 'folds' section (n >= 2) in the configuration file")
            if not 0 <= self.fold < self.n_folds:
                raise ValueError(f"--fold {self.fold}: must be in 0..{self.n_folds - 1}")
            self.output_file = self.output_file.replace(".h5", f"_fold{self.fold}.h5")
        self.check_output()
        self.dataset = Dataset(self)
        if self.fully_matched:
            self.select_fully_matched()

    def get_sample_name(self, input_file):
        '''Get the sample name (mapping_sample key) from the input file name, None if no key matches:
        that (sub)sample is not in the training (e.g. the 5FS tt+B, see spanet_training.CLASSES).'''
        sample_list = []
        for sample in self.mapping_sample.keys():
            if sample in os.path.basename(input_file):
                sample_list.append(sample)
        if len(sample_list) == 0:
            return None
        elif len(sample_list) > 1:
            raise ValueError(f"""Multiple sample names found in the input file name: {input_file}.
                                A single sample name should be specified in the file name.\n
                                Available samples: {self.mapping_sample.keys()}""")
        return sample_list[0]

    def build_labels(self, df, sample):
        '''Build labels for the classification nodes: per class, 1 for the class of this sample and 0
        otherwise. Several keys can share a class (tt+C and tt+LF -> ttlf): looping over the keys, a later
        key of the same class used to reset the column to 0 (only these per-class columns; the training
        target "signal" below was right).'''
        own = self.mapping_sample[sample]
        for label in dict.fromkeys(self.mapping_sample.values()):
            df[label] = ak.values_astype(np.full(len(df), int(label == own), dtype=int), int)

        # Define one hot encoded label for multiclassifier
        if self.one_hot_encoding:
            print("TRUE===============================")
            for label, mapping in self.mapping_encoding.items():
                df[label] = ak.values_astype(np.ones(len(df), dtype=int) * mapping[sample], int)
        return df

    def scale_weights(self, df, sample):
        '''Scale the event weights by a factor as specified in the configuration file.'''
        if sample not in self.weights_scale.keys():
            raise ValueError(f"Sample {sample} not found in the weights_scale dictionary.")
        for s, factor in self.weights_scale.items():
            if s == sample:
                # Overwrite the event weights with the scaled weights
                df["event"] = ak.with_field(df.event, factor * df.event.weight, "weight")
        return df

    def load_input(self):
        '''Load the input file.'''
        # Check if the parquet files exist
        for input_file in self.input_files:
            if not os.path.exists(input_file):
                raise ValueError(f"Input file {input_file} does not exist.")
            if not input_file.endswith(".parquet"):
                raise ValueError(f"Input file {input_file} should have the `.parquet` extension.")
        # Files of (sub)samples without a class (no mapping_sample key) are not in the training
        skipped = [f for f in self.input_files if self.get_sample_name(f) is None]
        if skipped:
            print(f"Skipped, not in the training (no class in mapping_sample): {len(skipped)} files")
            for f in skipped:
                print(f"  {f}")
        input_files = [f for f in self.input_files if f not in skipped]
        if not input_files:
            raise ValueError(f"No input file matches a class of mapping_sample {list(self.mapping_sample)}")
        # Read the parquet files
        print(f"Reading {len(input_files)} parquet files: ", input_files)
        dfs = []
        for input_file in input_files:
            print(f"Reading file: {input_file} (class {self.mapping_sample[self.get_sample_name(input_file)]})")
            df = ak.from_parquet(input_file)
            # --- DEBUGGING BLOCK START ---
            if "FatJetSorted" in df.fields:
                if "bbtag" in df["FatJetSorted"].fields:
                    print(f"  -> [OK] FatJetSorted.bbtag exists. Type: {ak.type(df['FatJetSorted']['bbtag'])}")
                else:
                    print(f"  -> [ERROR] 'bbtag' is MISSING in FatJetSorted in file: {input_file}")
            else:
                print(f"  -> [ERROR] 'FatJetSorted' is MISSING entirely in file: {input_file}")
            # --- DEBUGGING BLOCK END ---
            # For data, save weights of 1 for all events
            if self.has_data & (not "event" in df.fields):
                df["event"] = ak.zip({"weight": np.ones(len(df), dtype=float)})
            # Reweigh the events by a factor
            if self.reweigh:
                df = self.scale_weights(df, self.get_sample_name(input_file))
            # Get sample name from the input file name
            df = self.build_labels(df, self.get_sample_name(input_file))
            dfs.append(df)
        # Return the concatenated dataframe
        # If shuffle is True, the events are randomly shuffled
        print(dfs)
        df_concat = ak.concatenate(dfs)
        df_concat = self.apply_min_xbb(df_concat)
        if self.shuffle:
            df_concat = df_concat[np.random.permutation(len(df_concat))]
        if self.entrystop:
            df_concat = df_concat[:self.entrystop]
        return df_concat

    def load_config(self):
        '''Load the config file with OmegaConf and read the input features.'''
        self.cfg = OmegaConf.load(self.cfg)
        print("Reading configuration file: ")
        print(OmegaConf.to_yaml(self.cfg))
        self.input_features = self.cfg["input"]
        self.collection = self.cfg["collection"]
        self.targets = self.cfg["particles"]
        self.classification_targets = self.cfg["classification"]
        self.frac_train = self.cfg["frac_train"]
        self.mapping_sample = self.cfg["mapping_sample"]
        self.one_hot_encoding = True if "mapping_encoding" in self.cfg else False
        if self.one_hot_encoding:
            self.mapping_encoding = self.cfg["mapping_encoding"]
        if "weights_scale" in self.cfg:
            self.weights_scale = self.cfg["weights_scale"]
        # Optional Xbb settings of this training (make_spanet_configs.py from spanet_training.XBB_WPS /
        # TRAIN_MIN_XBB): xbb_wp_<WP> inputs = score >= cut, built here from the continuous score, and a
        # cut on the candidate (first fat jet of the collection). The parquet does not depend on them.
        xbb = self.cfg["xbb"] if "xbb" in self.cfg else None
        self.xbb_collection = xbb["collection"] if xbb else None
        self.xbb_score = xbb["score"] if xbb else None
        self.xbb_wps = dict(xbb["wps"]) if xbb and xbb.get("wps") else {}
        self.min_xbb = xbb.get("min") if xbb else None
        # Optional k-fold split on the event number (make_spanet_configs.py from spanet_training.N_FOLDS)
        folds = self.cfg["folds"] if "folds" in self.cfg else None
        self.n_folds = int(folds["n"]) if folds else 1
        self.fold_key = (folds["collection"], folds["field"]) if folds else None

    def apply_min_xbb(self, df):
        """Keep the events whose candidate (first fat jet of the xbb collection) has score >= min (cfg "xbb")."""
        if self.min_xbb is None:
            return df
        score = df[self.xbb_collection][self.xbb_score]
        if score.ndim > 1:
            score = ak.firsts(score)
        keep = ak.to_numpy(ak.fill_none(score >= self.min_xbb, False))
        print(f"Xbb cut {self.xbb_collection}.{self.xbb_score} >= {self.min_xbb}: {keep.sum()} of {len(keep)} events kept")
        return df[keep]

    def check_output(self):
        '''Check the output file extension and if it already exists.'''
        # Check the output file extension
        filename, file_extension = os.path.splitext(self.output_file)
        if not file_extension == ".h5":
            raise ValueError(f"Output file {self.output_file} should be in .h5 format.")
        # Check if output file exists
        if os.path.exists(self.output_file):
            raise ValueError(f"Output file {self.output_file} already exists.")
        os.makedirs(os.path.abspath(os.path.dirname(self.output_file)), exist_ok=True)

    def select_fully_matched(self):
        '''Select only fully matched events.'''
        mask_fullymatched = ak.sum(self.dataset.df[self.collection["Jet"]].matched == True, axis=1) >= 5
        mask_fullymatched = mask_fullymatched & (ak.sum(self.dataset.df[self.collection["FatJet"]].matched == True, axis = 1) == 1)
        #mask_fullymatched = ak.sum(self.dataset.df[self.collection["Jet"]].matched == True, axis=1) >= 6
        df = self.dataset.df[mask_fullymatched]
        jets = df[self.collection["Jet"]]

        # We require exactly 2 jets from the Higgs, 3 jets from the W or hadronic top, and 1 lepton from the leptonic top
        #jets_higgs = jets[jets.prov == 1]
        #mask_match = ak.num(jets_higgs) == 2

        jets_w_thadr = jets[(jets.prov == 5) | (jets.prov == 2)]
        mask_match = mask_match & (ak.num(jets_w_thadr) == 3)

        jets_tlep = jets[jets.prov == 3]
        mask_match = mask_match & (ak.num(jets_tlep) == 1)

        df = df[mask_match]
        print(f"Selected {len(df)} fully matched events")

        self.dataset.df = df

    def create_groups(self):
        '''Create the groups in the h5 file.'''
        for target in self.targets:
            self.file.create_group(f"{SpecialKey.Targets.value}/{target}")
        for object in self.input_features.keys():
            self.file.create_group(f"{SpecialKey.Inputs.value}/{object}")
        for group in self.classification_targets:
            self.file.create_group(f"{SpecialKey.Classifications.value}/{group}")

    def create_targets(self, df):
        jets = df[self.collection["Jet"]]
        fatjets = df[self.collection["FatJet"]]
        indices = ak.local_index(jets)
        print("Jets:", ak.num(jets))
        print("FatJets:", ak.local_index(fatjets))
        print("indices:", indices)

        for target in self.targets:
            # no jets to attribute to the H, so we need to define it as just the FatJet

            if target == "h":
                mask = jets.prov == 1 # H->b1b2
                # We select the local indices of jets matched with the Higgs
                # The indices are padded with None such that there are 2 entries per event
                # The None values are filled with -1 (a nan value).
                indices_prov = ak.fill_none(ak.pad_none(indices[mask], 2), -1)

                index_b1 = indices_prov[:,0]
                print("index_b1", index_b1)
                index_b2 = indices_prov[:,1]
                print("index_b2", index_b2)

                self.file.create_dataset(f"{SpecialKey.Targets.value}/h/b1", np.shape(index_b1), dtype='int64', data=index_b1)
                self.file.create_dataset(f"{SpecialKey.Targets.value}/h/b2", np.shape(index_b2), dtype='int64', data=index_b2)

            elif target == "t1":
                mask = jets.prov == 5 # W->q1q2 from t1
                indices_prov = ak.fill_none(ak.pad_none(indices[mask], 2), -1)

                index_q1 = indices_prov[:,0]
                index_q2 = indices_prov[:,1]
                print("index_q1", index_q1)

                mask = jets.prov == 2 # t1->Wb
                index_b_hadr = ak.fill_none(ak.pad_none(indices[mask], 1), -1)[:,0]

                self.file.create_dataset(f"{SpecialKey.Targets.value}/t1/q1", np.shape(index_q1), dtype='int64', data=index_q1)
                self.file.create_dataset(f"{SpecialKey.Targets.value}/t1/q2", np.shape(index_q2), dtype='int64', data=index_q2)
                self.file.create_dataset(f"{SpecialKey.Targets.value}/t1/b", np.shape(index_b_hadr), dtype='int64', data=index_b_hadr)

            elif target == "t2":
                mask = jets.prov == 3 # t2->b
                index_b_lep = ak.fill_none(ak.pad_none(indices[mask], 1), -1)[:,0]

                self.file.create_dataset(f"{SpecialKey.Targets.value}/t2/b", np.shape(index_b_lep), dtype='int64', data=index_b_lep)

            else:
                raise NotImplementedError

    def create_classifications(self, df):
        '''Create the classification targets in the h5 file.'''
        for group, targets in self.classification_targets.items():
            for target in targets:
                if group == SpecialKey.Event.value:
                    try:
                        values = df[target]
                    except:
                        raise Exception(f"Target {target} not found in the dataframe.")
                    self.file.create_dataset(f"{SpecialKey.Classifications.value}/{group}/{target}", np.shape(values), dtype='int64', data=values)
                    print(group, target, values)
                else:
                    raise NotImplementedError

    def create_weights(self, df):
        '''Create the weights in the h5 file.'''
        weights = df.event.weight
        print("Creating dataset: ", f"{SpecialKey.Weights.value}/weight")
        self.file.create_dataset(f"{SpecialKey.Weights.value}/weight", np.shape(weights), dtype='float32', data=weights)

    def create_inputs(self, df):
        '''Create the input arrays in the h5 file.'''
        features = self.get_object_features(df)

        for obj, feats in features.items():
            for feat, val in feats.items():
                if feat == "MASK":
                    dtype = 'bool'
                else:
                    dtype = 'float32'
                dataset_name = f"{SpecialKey.Inputs.value}/{obj}/{feat}"
                print("Creating dataset: ", dataset_name)
                print("Shape is:", np.shape(val))
                ds = self.file.create_dataset(dataset_name, np.shape(val), dtype=dtype, data=val)

    def get_object_features(self, df):

        df_features = defaultdict(dict)
        print(df_features)
        for obj, features in self.input_features.items():

            features_dict = {}
            collection = self.collection[obj]

            if (collection in df.fields):
                objects = df[collection]
                for feat in features:
                    if feat == "MASK":
                        continue
                    if feat in ["sin_phi", "cos_phi"]:
                        phi = objects["phi"]
                        if feat == "sin_phi":
                            values = np.sin(phi)
                        elif feat == "cos_phi":
                            values = np.cos(phi)
                    elif feat == "is_electron":
                        values = ak.values_astype(abs(objects["pdgId"]) == 11, int)
                    elif feat.startswith("xbb_wp_") and collection == self.xbb_collection and feat[7:] in self.xbb_wps:
                        # from the continuous score with this training's working point (cfg "xbb")
                        values = ak.values_astype(objects[self.xbb_score] >= self.xbb_wps[feat[7:]], int)
                    else:
                        values = objects[feat]
                    if objects.ndim == 1:
                        features_dict[feat] = ak.to_numpy(values)
                    elif objects.ndim == 2:
                        features_dict[feat] = ak.to_numpy(ak.fill_none(ak.pad_none(values, 16, clip=True), 0))
                    else:
                        raise NotImplementedError

                if "MASK" in features:
                    if not "pt" in features:
                        raise NotImplementedError
                    features_dict["MASK"] = ~(features_dict["pt"] == 0)
            else:
                raise ValueError(f"Collection {collection} not found in the parquet file.")
            df_features[obj] = features_dict
        return df_features

    def h5_tree(self, val, pre=''):
        items = len(val)
        for key, val in val.items():
            items -= 1
            if items == 0:
                # the last item
                if type(val) == h5py._hl.group.Group:
                    print(pre + '└── ' + key)
                    self.h5_tree(val, pre+'    ')
                else:
                    print(pre + '└── ' + key + ' (%d)' % len(val))
            else:
                if type(val) == h5py._hl.group.Group:
                    print(pre + '├── ' + key)
                    self.h5_tree(val, pre+'│   ')
                else:
                    print(pre + '├── ' + key + ' (%d)' % len(val))

    def print(self):
        '''Print the h5 file tree.'''
        self.h5_tree(self.file)

    def save_h5(self, dataset_type):
        '''Save the h5 file.'''
        assert dataset_type in ["train", "test"], f"Dataset type `{dataset_type}` not recognized."

        df = getattr(self.dataset, dataset_type)
        output_file = self.output_file.replace(".h5", f"_{dataset_type}_{len(df)}.h5")

        print("Creating output file: ", output_file)
        self.file = h5py.File(output_file, "w")
        self.create_groups()
        if not self.has_data:
            self.create_targets(df)
        self.create_classifications(df)
        self.create_inputs(df)
        self.create_weights(df)
        print(self.file)
        self.print()
        self.file.close()

    def save_h5_all(self):
        '''Save the h5 file for both the training and testing datasets.'''
        for dataset in ["train", "test"]:
            print(f"Processing dataset: {dataset} ({len(getattr(self.dataset, dataset))} events)")
            self.save_h5(dataset)

class Dataset:
    def __init__(self, h5_dataset : H5Dataset):
        self.df = h5_dataset.load_input()
        self.frac_train = h5_dataset.frac_train
        self.fold, self.n_folds, self.fold_key = h5_dataset.fold, h5_dataset.n_folds, h5_dataset.fold_key
        if self.fold is not None:
            n_in = int(self.in_fold().sum())
            print(f"Fold {self.fold} of {self.n_folds} ({'.'.join(self.fold_key)} % {self.n_folds}): "
                  f"train {len(self.df) - n_in} events (other folds), test {n_in} events (this fold)")

    def in_fold(self):
        '''Events of this fold: event number % n_folds == fold.'''
        collection, field = self.fold_key
        if collection not in self.df.fields or field not in self.df[collection].fields:
            raise ValueError(f"k-fold split: no {collection}.{field} (event number) in the parquet files")
        return ak.to_numpy(self.df[collection][field]).astype(np.int64) % self.n_folds == self.fold

    @property
    def train(self):
        '''Training dataset: the first `frac_train` of the (shuffled) events, or with a fold the events of
        the other folds.'''
        if self.fold is not None:
            return self.df[~self.in_fold()]
        return self.df[:int(self.frac_train*len(self.df))]

    @property
    def test(self):
        '''Testing dataset: the rest, or with a fold the events of this fold (those the model is applied to).'''
        if self.fold is not None:
            return self.df[self.in_fold()]
        return self.df[int(self.frac_train*len(self.df)):]
