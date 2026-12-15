import ROOT
import sys
import os
import yaml
import importlib

import FLAF.Common.Utilities as Utilities
from FLAF.Common.Setup import Setup


setup = Setup.getGlobal(
    os.environ["ANALYSIS_PATH"], "Run3_2022", None
)

analysis_import = setup.global_params["analysis_import"]
analysis = importlib.import_module(f"{analysis_import}")
processes_cfg_dict = setup.phys_model._processes
print(setup.parent_processes)
print(setup.datasets)
# print(processes_cfg_dict)
# print(setup.phys_model.processes("signals"))
# print(setup.phys_model.processes("backgrounds"))
# print(setup.phys_model.processes("data"))
'''
proc_plotting_info_dict = {
    proc_name: {
        "color_mplhep": proc_cfg.get("color_mplhep", "gray"),
        "scale":proc_cfg.get("scale",1.0),
    }
    for proc_name, proc_cfg in setup.parent_processes.items()
}

page_cfg = os.path.join(os.environ["ANALYSIS_PATH"], f'config', f'plot',f"cms_stacked.yaml")
with open(page_cfg, 'r') as f:
    page_cfg_dict = yaml.safe_load(f)
page_cfg_custom = os.path.join(os.environ["ANALYSIS_PATH"], f'config', f'plot',f"{args.period}.yaml")
with open(page_cfg_custom, 'r') as f:
    page_cfg_custom_dict = yaml.safe_load(f)
print(phys_model_cfg_dict.processes("data"))
phys_model_dict = {
    'signals':phys_model_cfg_dict.processes("signals"),
    'backgrounds':phys_model_cfg_dict.processes("backgrounds"),
    'data':phys_model_cfg_dict.processes("data"),
    'data_obs':phys_model_cfg_dict.processes("data_obs")
}
signals = phys_model_dict['signals']
backgrounds = phys_model_dict['backgrounds']

all_contributions = backgrounds
if args.wantSignal:
    all_contributions+=signals
if args.wantData:
    all_contributions+=['data_obs']
if args.contribution != 'all':
    all_contributions = args.contribution.split(",")
    '''

    $ law run AnaTupleMergeTask --period Run3_2022 --version v0_FromCentralNanoAOD_AndShifted