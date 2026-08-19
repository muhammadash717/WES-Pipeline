

from time import sleep
import os
        
path_to_pipeline_script = "/mnt/data/WES-Pipeline/scripts/pipeline.sh"
r1_files_paths = "/home/muhammad/samples.txt"

with open(r1_files_paths) as f:
    current_r1_files = f.read().split("\n")

while True:

    with open(r1_files_paths) as f:
        new_r1_check = f.read().split("\n")

    if len(new_r1_check) > len(current_r1_files):

        new_r1_files = list(set(new_r1_check) - set(current_r1_files))
        del current_r1_files
        current_r1_files = new_r1_check

        for r1 in new_r1_files:
            os.system(f'bash {path_to_pipeline_script} {r1}')

    elif len(new_r1_check) < len(current_r1_files):
        del current_r1_files
        current_r1_files = new_r1_check
    
    else:
        sleep(3600 * 3)      # Check every 3 hours