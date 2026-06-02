#!/usr/bin/env python3

#urgent to do in priorfile IM/AM/SC:
#ajouter tbott_3/Nbott3 pour topo1  : OK - A modifier dans tous les exports
#ajouter tbott_1/Nbott1 pour topo2  : OK - A modifier dans tous les exports
#ajouter tbott_2/Nbott2 pour topo3  : OK - A modifier dans tous les exports
#SC/IM: ajouter les m12/m21/m13/m31/m23/m32 partout ou ils manquent. L'ordre devrait etre toujours le même
#AM: on laisse tel quel (à corriger probablement ci-dessous)
#################################################################################################################################
#################################################################################################################################
#####                                                                                                                       #####
#####    This file is part of Demographic Inferences with Linked Selection : DILS.                                          #####
#####                                                                                                                       #####   
#####    DILS is free software: you can redistribute it and/or modify                                                       #####
#####    it under the terms of the GNU General Public License as published by                                               #####
#####    the Free Software Foundation, either version 3 of the License, or                                                  #####
#####    (at your option) any later version.                                                                                #####
#####                                                                                                                       #####    
#####    DILS is distributed in the hope that it will be useful,                                                            #####
#####    but WITHOUT ANY WARRANTY; without even the implied warranty of                                                     #####
#####    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                                                      #####
#####    GNU General Public License for more details.                                                                       #####
#####                                                                                                                       #####    
#####    You should have received a copy of the GNU General Public License                                                  #####
#####    along with DILS.  If not, see <https://www.gnu.org/licenses/>.                                                     #####
#####                                                                                                                       #####    
#####    Please send bugreports with examples or suggestions to                                                             #####
#####    camille.roux@univ-lille.fr                                                                                         #####
#####                                                                                                                       #####    
#####    Or write a post on https://groups.google.com/forum/#!forum/dils---demographic-inferences-with-linked-selection     #####
#####                                                                                                                       #####
#################################################################################################################################
#################################################################################################################################
import sys
import os
import time

if len(sys.argv) != 16:
    print("\n\tsubmit_simulations_3pop.py [outgroup] [nmultilocus] [iteration] [model: SI_x AM_x IM_x SC_x ] [topology: 1 or 2] [bottleneck: Y or N]  [sub_dir_sim] [genomicNe] [migType] ")
#    print("\n\tex: submit_simulations_3pop.py 1 1000 2 SI_1N topo1 Y pop1 pop2 pop3  sim_topo1_SI_1N SI_1N config.yaml Ng4PymB1dy beta\n\tto simulate 1000 multilocus simulations at the second iteration, in the folder sim_SI_1N, with outgroup") 
    sys.exit(0)
    print("\n\tex: submit_simulations_3pop.py 1 1000 2 IM_2N_2M topo1 Y topo1_bott_IM_2N_2M Ng4PymB1dy 2N 2M  \n\tto simulate 1000 multilocus simulations at the second iteration, in the folder sim_SI_1N, with outgroup") 
    print("\n\tsubmit_simulations_3pop.py [outgroup] [nmultilocus] [iteration] [model: SI_x AM_x IM_x SC_x ] [topology: 1 or 2] [bottleneck: Y or N] [nameA] [nameB] [nameC] [sub_dir_sim] [sub_dir_model] [config_yaml] [project's directory name, i.e, timeStamp] [beta or bimodal] [binpath]")

outgroup = int(sys.argv[1])
nmultilocus = int(sys.argv[2]) # 10000
iteration = int(sys.argv[3]) # 2
model = sys.argv[4]
topology = sys.argv[5]
bottleneck=sys.argv[6]
sub_dir_sim = sys.argv[7] # name of the subdir where the simulations will be run
sub_dir_model = sub_dir_sim #sys.argv[8] # name of the sub_sub_dir containing ABCstat.txt
genomicNe = sys.argv[8]
MigType = sys.argv[9]
migAB= sys.argv[10]
migBA= sys.argv[11]
migAC= sys.argv[12]
migCA= sys.argv[13]
migBC= sys.argv[14]
migCB= sys.argv[15]

timeStamp="01_results/"
binpath = "/home/quentin/10.collab/riccardo/26_05/bin/" #to be pass in configfile.yaml

path = os.getcwd() + '/{0}'.format(timeStamp)

test_bpfile = os.path.isfile('{0}/bpfile'.format(path))
if test_bpfile == False:
	sys.exit('\n\tERROR in submit_simulations_2pop.py : the file {0}/bpfile is not found\n'.format(path))
else:
	infile = open('{0}/bpfile'.format(path), 'r')
	tmp = infile.readline()
	tmp = infile.readline().strip().split('\t')
	nlocus = len(tmp)
	infile.close()

datapath = path + '/{0}/{1}_{2}'.format(sub_dir_sim, sub_dir_sim, iteration ) 

create = "mkdir -p {0};".format(datapath)
create += "cp {0}/bpfile {1}; ".format(path, datapath)
create += "cp {0}/config3pop.yaml {1}; ".format(path, datapath)
os.system(create)

#datapath=" "
priorcommand=" "
priorcommand=" datapath={0}".format(path)
priorcommand+=" simulationpath={0}".format(datapath)
priorcommand+=" model={0} ".format(model)
priorcommand+=" topology={0} ".format(topology)
#priorcommand+=" mutation={0} ".format(mutation)
priorcommand+=" nMultilocus={0} ".format(nmultilocus)
priorcommand+=" bottleneck={0} ".format(bottleneck)
priorcommand+=" AB={0}".format(migAB) 
priorcommand+=" BA={0}".format(migBA) 
priorcommand+=" BC={0}".format(migBC) 
priorcommand+=" CB={0}".format(migCB) 
priorcommand+=" AC={0}".format(migAC) 
priorcommand+=" CA={0}".format(migCA) 
priorcommand+=" Ne={0}".format(genomicNe) 
priorcommand+=" MigType={0}".format(MigType) 

#priorgen.py datapath=/home/quentin/TESTING  simulationpath=/home/quentin/TESTING/01_results/topo1_bottY_IM_2M_1N \
#        model=IM  topology=topo1 mutation=mu \
#        nMultilocus=50 bottleneck=Y AB=1 BA=1 BC=1 CB=1 AC=1 CA=1  \
#        Ne=1N MigType=2M

print("topo is: ", topology)
print("bott is: ", bottleneck)
print("model is: ", model)

mscommand = ""
if "AM" in model:
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        print("here")
        mscommand="-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs  -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 3 1 -en tbs 1 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 3 1 -en tbs 1 tbs -ej tbs 2 1 -eN tbs tbs"

if "SI" in model:
    print("si")
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0  -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 3 2 0 -em tbs 2 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0  -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 3 2 0 -em tbs 2 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -ej tbs 2 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 2 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -ej tbs 3 1 -en tbs 1 tbs  -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 3 1 -en tbs 1 tbs -ej tbs 2 1 -eN tbs tbs"

if "SC" in model:
    print("sc")
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0  -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 3 2 0 -em tbs 2 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0  -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 3 2 0 -em tbs 2 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -ej tbs 2 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 2 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -ej tbs 3 1 -en tbs 1 tbs  -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 3 1 -en tbs 1 tbs -ej tbs 2 1 -eN tbs tbs"



if "IM" in model:
    print("IM")
    if topology == "topo1" and bottleneck == "N":
        mscommand ="-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "N":
        mscommand ="-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs"


if mscommand == "":
    print("You specified a wrong model: SI_x, AM_x, AM_x or SC_x\n")
    sys.exit()

tmp = "cd {0}; ".format(datapath)
tmp += "python3 {0}priorgen3pop.py {1} | {0}msnsam tbs {2} {3} |pypy {0}mscalc_3pop.py {4}".format(binpath, priorcommand , nmultilocus*nlocus, mscommand, outgroup )
#tmp += "python3 {0}priorgen3pop.py {1} > res ; {0}msnsam tbs {2} {3} ".format(binpath, priorcommand , nmultilocus*nlocus, mscommand)

print(tmp)
os.system(tmp) # to submit the job using slurm

