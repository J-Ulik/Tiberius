import sys
import os
#import Tiberius

Tiberius_path = "/".join(sys.argv[0].split("/")[:-1])
starting_bin = int(sys.argv[1])
stopping_bin = int(sys.argv[2])

for i in range(starting_bin,stopping_bin):
	os.system("python %sgppm_fit.py %d"%(Tiberius_path,i))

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
