import sys
import os
#import Tiberius
import subprocess
from time import sleep

Tiberius_path = "/".join(sys.argv[0].split("/")[:-1])
starting_bin = int(sys.argv[1])
stopping_bin = int(sys.argv[2])
max_processes = int(sys.argv[3])

processes = []

for i in range(starting_bin,stopping_bin):
    processes.append(subprocess.Popen(["nice", "-n", "19", "python", "%sgppm_fit.py" %Tiberius_path, str(i)]))
    while len(processes) >= max_processes:
        processes = [p for p in processes if p.poll() is None]
        sleep(5)

for process in processes:
    process.wait()

os.system("python %splot_output.py -s -st -cp"%Tiberius_path)
os.system("python %smodel_table_generator.py"%Tiberius_path)
try:
    os.system("mkdir tables")
    os.system("mkdir plots")
    os.system("mkdir pickled_objects")
except:
    pass

os.system("mv *.pickle pickled_objects/")
os.system("mv *.txt tables/")
os.system("mv *.png plots/")
os.system("mv *.pdf plots/")
