from runnerClass import *
import re
import numpy as np


def main():
    runner = Runner()
    nml_name1 = "physical_parameters"
    nml_name2 = "calculation_parameters"

    # Bz = [1.0,2.0,3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.0, 11.0, 12.0]
    # for b in Bz:
    #     runner.run_slurm_param_value([(nml_name1, "sigma", b)], runsDir="STO-self_focusing/nov/mixing", machine="default")
    runner.run_slurm_param_value([(nml_name2, "tol", 1.0e-9)], runsDir="STO-self_focusing/dec/conv_tests", machine="default")
    runner.run_slurm_param_value([(nml_name2, "tol", 1.0e-10)], runsDir="STO-self_focusing/dec/conv_tests", machine="default")
    runner.run_slurm_param_value([(nml_name2, "tol", 1.0e-11)], runsDir="STO-self_focusing/dec/conv_tests", machine="default")
    runner.run_slurm_param_value([(nml_name2, "tol", 1.0e-12)], runsDir="STO-self_focusing/dec/conv_tests", machine="default")
   
if __name__ == "__main__":
    main()