from src.common.common import page_setup, save_params
from src.TargetedAcquisitionWorkflow import TargetedAcquisitionWorkflow

params = page_setup()
wf = TargetedAcquisitionWorkflow()
wf.show_execution_section(results_page=str(wf.results_page), results_label="Explore results")
save_params(params)
