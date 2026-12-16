from runnerClass import *
import re
import numpy as np


def main():
    runner = Runner()
    nml_name1 = "physical_parameters"
    nml_name2 = "calculation_parameters"

    Bz = [1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0, 11.0, 12.0]
    runner.run_slurm_param_value([(nml_name1, "sigma", 2.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 4.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 6.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 8.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 10.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 12.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    runner.run_slurm_param_value([(nml_name1, "sigma", 14.0)], runsDir="STO-self_focusing/dec/z_well_tests/focused/newconv/sigma/m07", machine="default")
    # for b in Bz:
    #     runner.run_slurm_param_value([(nml_name1, "sigma", b)], runsDir="STO-self_focusing/nov/mixing", machine="default")
    
if __name__ == "__main__":
    main()