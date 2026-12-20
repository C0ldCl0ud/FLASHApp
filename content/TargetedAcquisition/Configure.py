from src.common.common import page_setup, save_params
from src.TargetedAcquisitionWorkflow import TargetedAcquisitionWorkflow

params = page_setup()
wf = TargetedAcquisitionWorkflow()
wf.analysis_section()
wf.show_parameter_section()
wf.show_run_button(str(wf.run_page), label="Run analysis", summary="Generate targeted inclusion lists")
save_params(params)
