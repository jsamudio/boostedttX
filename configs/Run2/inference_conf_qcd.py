# Inference for the 'qcd' sample group (samples.GROUPS['qcd']), as Run 3: QCD is not in the cards; its
# outputs feed the negligibility check (common/minor_process_check.py) and the Data/MC plots.
#   pocket-coffea run --cfg inference_conf_qcd.py -o outputs/nominal/qcd
# Eras / samples / jet variation can be set with PC_ERAS, PC_SAMPLES, PC_JEC_VARIATION (see inference_common.py).
from inference_common import build_config, RUN_OPTIONS

cfg = build_config("qcd")
run_options = RUN_OPTIONS
