from src.common.common import page_setup, save_params
from src.TargetedAcquisitionWorkflow import TargetedAcquisitionWorkflow

params = page_setup()
wf = TargetedAcquisitionWorkflow()
wf.show_results_download_section()
save_params(params)
