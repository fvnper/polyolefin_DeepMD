"""Active learning, single polyethylene chain: compute the force disagreement between
four models from their separate LAMMPS reruns.

The data is not included.
"""

# --- file paths: change these for your system ---
# Model 2 ran the simulation. The other models recomputed the forces on the same frames.
dump_model2 = 'ensemble2/T_400K/single_PE_nomin_2.dump'
dump_model1 = 'ensemble2/T_400K/rerun_ensemble1/single_PE_nomin_1.dump'
dump_model3 = 'ensemble2/T_400K/rerun_ensemble3/single_PE_nomin_3.dump'
dump_model4 = 'ensemble2/T_400K/rerun_ensemble4/single_PE_nomin_4.dump'

# --- cell 0 ---
import os
import numpy as np
import math
import matplotlib.pyplot as plt

# --- cell 1 ---
def search_string_in_file(file_name, string_to_search):
    """Search for the given string in file and return lines containing that string,
    along with line numbers"""
    line_number = 0
    list_of_results = []
    # Open the file in read only mode
    with open(file_name, 'r') as read_obj:
        # Read all lines in the file one by one
        for line in read_obj:
            # For each line, check if line contains the string
            line_number += 1
            if string_to_search in line:
                # If yes, then add the line number & line as a tuple in the list
                list_of_results.append((line_number, line.rstrip()))
    # Return list of tuples containing line numbers and lines where string is found
    return list_of_results

# --- cell 2 ---
list_timestep_positions = search_string_in_file(dump_model2,'TIMESTEP')
print(list_timestep_positions)
total_frames = len(list_timestep_positions)
total_chains = 1
chain_length = 22
print(total_frames)

# --- cell 3 ---
file1 = open(dump_model2, 'r')
file2 = open(dump_model1, 'r')
file3 = open(dump_model3, 'r')
file4 = open(dump_model4, 'r')

data_dump1 = file1.readlines()
data_dump2 = file2.readlines()
data_dump3 = file3.readlines()
data_dump4 = file4.readlines()
timesteps = np.arange(total_frames)
for i in range(total_frames):
    position = list_timestep_positions[i][0]
    timesteps[i] = 2 * int(data_dump1[position])/1000
#print(timesteps) # in ps

#getting the box dimensions
print(data_dump1[5])
line_split = data_dump1[5].split()
box_min = round(float(line_split[0]),3)
box_max = round(float(line_split[1]),3)
box_length = box_max - box_min
box_volume = pow(box_length,3)
print(box_min,"      ", box_max,"     ",box_length)

#getting the molecular weight of the polymer
UA_unit_mass = 14.02
Mw_chain = chain_length * UA_unit_mass
print("Molecular Weight of the chain (g/mol):", Mw_chain)

# --- cell 4 ---
fx_1 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fy_1 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fz_1 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fx_2 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fy_2 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fz_2 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fx_3 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fy_3 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fz_3 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fx_4 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fy_4 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
fz_4 = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)
f_deviation = np.zeros((total_frames+1,total_chains+1,chain_length+1),dtype=float)

#read the positions from each trajectory file
for i in range(total_frames):
    #print(i)
    position = list_timestep_positions[i][0]
    count = 0
    for j in range(total_chains):
        for k in range(chain_length):
            line1 = data_dump1[position + 8 + k + (count*chain_length)]
            line_split1 = line1.split()
            line2 = data_dump2[position + 8 + k + (count*chain_length)]
            line_split2 = line2.split()
            line3 = data_dump3[position + 8 + k + (count*chain_length)]
            line_split3 = line3.split()
            line4 = data_dump4[position + 8 + k + (count*chain_length)]
            line_split4 = line4.split()
            #print(line_split1)
            fx_1[i+1,j+1,k+1] = line_split1[8]
            fy_1[i+1,j+1,k+1] = line_split1[9]
            fz_1[i+1,j+1,k+1] = line_split1[10]
            fx_2[i+1,j+1,k+1] = line_split2[8]
            fy_2[i+1,j+1,k+1] = line_split2[9]
            fz_2[i+1,j+1,k+1] = line_split2[10]
            fx_3[i+1,j+1,k+1] = line_split3[8]
            fy_3[i+1,j+1,k+1] = line_split3[9]
            fz_3[i+1,j+1,k+1] = line_split3[10]
            fx_4[i+1,j+1,k+1] = line_split4[8]
            fy_4[i+1,j+1,k+1] = line_split4[9]
            fz_4[i+1,j+1,k+1] = line_split4[10]
        #finding the position of the COM
        count = count + 1
print("reading the forces done!!!")

# --- cell 5 ---
# define the upper and lower limit of model deviation
sigma_low = 0.05
sigma_high = 1.0
n_ensembles = 4
#define error array
error_t = np.zeros(total_frames+1,dtype = float)
config_list = []

for i in range(total_frames):
    for j in range(total_chains):
        for k in range(chain_length):
            fx_avg = (fx_1[i+1,j+1,k+1] + fx_2[i+1,j+1,k+1] + fx_3[i+1,j+1,k+1] + fx_4[i+1,j+1,k+1])/4
            fy_avg = (fy_1[i+1,j+1,k+1] + fy_2[i+1,j+1,k+1] + fy_3[i+1,j+1,k+1] + fy_4[i+1,j+1,k+1])/4
            fz_avg = (fz_1[i+1,j+1,k+1] + fz_2[i+1,j+1,k+1] + fz_3[i+1,j+1,k+1] + fz_4[i+1,j+1,k+1])/4
            f_dev1 = pow(fx_1[i+1,j+1,k+1] - fx_avg,2) + pow(fy_1[i+1,j+1,k+1] - fy_avg,2) + pow(fz_1[i+1,j+1,k+1] - fz_avg,2)
            f_dev2 = pow(fx_2[i+1,j+1,k+1] - fx_avg,2) + pow(fy_2[i+1,j+1,k+1] - fy_avg,2) + pow(fz_2[i+1,j+1,k+1] - fz_avg,2)
            f_dev3 = pow(fx_3[i+1,j+1,k+1] - fx_avg,2) + pow(fy_3[i+1,j+1,k+1] - fy_avg,2) + pow(fz_3[i+1,j+1,k+1] - fz_avg,2)
            f_dev4 = pow(fx_4[i+1,j+1,k+1] - fx_avg,2) + pow(fy_4[i+1,j+1,k+1] - fy_avg,2) + pow(fz_4[i+1,j+1,k+1] - fz_avg,2)
            f_d = (f_dev1 + f_dev2 + f_dev3 + f_dev4)/4
            f_deviation[i+1,j+1,k+1] = pow(f_d,0.5)
            #print(f_deviation[i+1,j+1,k+1])
    max_deviation = np.max(f_deviation[i+1,:,:])
    #print(max_deviation)
    error_t[i+1] = max_deviation
    if error_t[i+1] > sigma_low and error_t[i+1] < sigma_high:
        print(error_t[i+1])
        config_list.append(i+1)

# --- cell 6 ---
# add the configurations to training data
print(config_list)
print(len(config_list))
