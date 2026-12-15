import os
import sys
import ROOT
import argparse
import glob
sys.path.append(os.environ["ANALYSIS_PATH"])

import FLAF.Common.Utilities as Utilities
from FLAF.Common.Setup import Setup
import FLAF.Common.BaselineSelection as Baseline
from pprint import pprint
from Corrections.Corrections import Corrections
ROOT.EnableThreadSafety()
import Analysis.H_mumu as analysis

def GetCutFlowReport(bin_dict, inFilePath):
    infile_root = ROOT.TFile.Open(inFilePath,"READ")
    cutFlowReport = infile_root.Get("Report")
    for bin_number in range(0,cutFlowReport.GetXaxis().GetNbins()+1):
        xaxis = cutFlowReport.GetXaxis()
        label = xaxis.GetBinLabel(bin_number)
        if label in bin_dict.keys():
            bin_dict[label] += cutFlowReport.GetBinContent(bin_number)
        else:
            bin_dict[label] = cutFlowReport.GetBinContent(bin_number)
        # print(cutFlowReport.GetXaxis().GetBinLabel(bin_number))
        # print(f"bin = {bin_number}, content = {cutFlowReport.GetBinContent(bin_number)}")
    infile_root.Close()

# ---------------------------------------------------------------------
def expand_filelist(patterns):
    files = []
    for p in patterns:
        files.extend(glob.glob(p))
    files = sorted(set(files))
    return files

parser = argparse.ArgumentParser()
parser.add_argument("--year", required=False, default="2022")
args = parser.parse_args()
period = f"Run3_{args.year}"
setup = Setup.getGlobal(os.environ["ANALYSIS_PATH"], period)

input_path = f"/eos/user/v/vdamante/H_mumu/anaTuples/v0_FromCentralNanoAOD_AndShifted/{period}"
data_patterns = [
    f"{input_path}/Muon_Run2022C/split/*.root",
    f"{input_path}/Muon_Run2022D/split/*.root",
    f"{input_path}/SingleMuon_Run2022C/split/*.root",
]

bin_dict = {}
full_data_list = expand_filelist(data_patterns)
# print(full_data_list)

for fileInPath in full_data_list:
    # print(f"Processing file: {fileInPath}")
    GetCutFlowReport(bin_dict, fileInPath)
# print(bin_dict)



dataset_name = 'data'
analysis.InitializeCorrections(setup, dataset_name="data", stage="HistTuple")

histTupleDef = Utilities.load_module(os.path.join(os.environ["ANALYSIS_PATH"],"Analysis/histTupleDef.py"))
histTupleDef.Initialize()
histTupleDef.analysis_setup(setup)
# pprint(vars(setup))
setup.global_params["process_name"] = 'Data_Muon'
setup.global_params["process_group"] = 'data'

setup.global_params["compute_rel_weights"] = False
df = ROOT.RDataFrame("Events", Utilities.ListToVector(full_data_list))

dfw = histTupleDef.GetDfw(df, setup, dataset_name="data")

print(f"before any further cut, there are {dfw.df.Count().GetValue()} entries")
print(f"""after requiring OS + muons baseline: before any further cut, there are {dfw.df.Filter("OS && baseline_WPIso_ML && mu_pt_sel").Count().GetValue()} entries""")
print(f"""after requiring OS + muons baseline + trigger: before any further cut, there are {dfw.df.Filter("OS && baseline_WPIso_ML && mu_pt_sel && trigger_sel").Count().GetValue()} entries""")
print(f"""after requiring OS + muons baseline + trigger + Jet cleaning and tag, excluding horn region: before any further cut, there are {dfw.df.Filter("OS && baseline_WPIso_ML && mu_pt_sel && trigger_sel && JetTagSel").Count().GetValue()} entries""")

print(f"""after requiring OS + muons baseline + trigger + Jet cleaning and tag, excluding horn region, and requiring Z sideband events: before any further cut, there are {dfw.df.Filter("OS && baseline_WPIso_ML && mu_pt_sel && trigger_sel && JetTagSel && Z_sideband").Count().GetValue()} entries""")
# '''