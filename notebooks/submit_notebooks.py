import os
import subprocess

# Define the base PBS script template
pbs_template = """#!/bin/bash
#PBS -N {job_name}
#PBS -A NCGD0011
#PBS -l select=1:ncpus=1:mem=10GB
#PBS -l walltime=01:00:00
#PBS -q casper
#PBS -j oe

source ~/.bashrc
conda activate /glade/work/gmarques/conda-envs/mom6-tools

papermill {notebook} {notebook}
"""

def submit_notebooks(directory):
    for file in os.listdir(directory):
        if file.endswith(".ipynb"):
            notebook_path = os.path.join(directory, file)
            job_name = os.path.splitext(file)[0]
            script_name = f"submit_{job_name}.sh"

            # Write the PBS script
            with open(script_name, "w") as f:
                f.write(pbs_template.format(job_name=job_name, notebook=file))

            # Submit the job
            subprocess.run(["qsub", script_name])
            print(f"Submitted {file} as {script_name}")

# Change '.' to the target directory if needed
submit_notebooks(".")

