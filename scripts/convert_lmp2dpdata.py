"""Convert LAMMPS trajectories of united-atom polyethylene to DeePMD-kit training data.

Original research code (2022-2023), exported from the notebook convert_lmp2dpdata.ipynb.
Only the file paths were changed: they are now set in one place below.
"""

# --- file paths ---
dump_400K = 'sample_data/polyethylene_400K.dump'
dump_500K = 'sample_data/polyethylene_500K.dump'
dump_600K = 'sample_data/polyethylene_600K.dump'
log_400K = 'sample_data/log.polyethylene_400K'
log_500K = 'sample_data/log.polyethylene_500K'
log_600K = 'sample_data/log.polyethylene_600K'
out_folder = 'converted'

# --- cell ---
import dpdata
import numpy as np
import os

# --- cell ---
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

# --- cell ---
list_timestep_positions1 = search_string_in_file(dump_400K,'TIMESTEP')
list_timestep_positions2 = search_string_in_file(dump_500K,'TIMESTEP')
list_timestep_positions3 = search_string_in_file(dump_600K,'TIMESTEP')
#print(list_timestep_positions)
frames1 = len(list_timestep_positions1)
frames2 = len(list_timestep_positions2)
frames3 = len(list_timestep_positions3)
total_frames = frames1 + frames2 + frames3
total_chains = 1
chain_length = 66
total_atoms = total_chains * chain_length
print(total_frames)

# --- cell ---
# get the total energy of each frame from the log file and covert it to deepMD compatible npy
energy_data = np.zeros(total_frames,dtype=float)
print(energy_data.shape)
file1 = open(log_400K,'r')
file2 = open(log_500K,'r')
file3 = open(log_600K,'r')

data_file1 = file1.readlines()
search_list = search_string_in_file(log_400K,'PotEng')
line_no = search_list[0][0]
print(line_no)
k = 0
for i in range(line_no,line_no+frames1):    
    print(data_file1[i])
    line_split = data_file1[i].split()
    energy_data[k] = round(float(line_split[3]) * 0.04336,4)   #converting kcal/mol to eV
    #print(energy_data[k])
    k = k + 1
    
data_file2 = file2.readlines()
search_list = search_string_in_file(log_500K,'PotEng')
line_no = search_list[0][0]
print(line_no)
for i in range(line_no,line_no+frames2):    
    print(data_file2[i])
    line_split = data_file2[i].split()
    energy_data[k] = round(float(line_split[3]) * 0.04336,4)   #converting kcal/mol to eV
    #print(energy_data[k])
    k = k + 1

data_file3 = file3.readlines()
search_list = search_string_in_file(log_600K,'PotEng')
line_no = search_list[0][0]
print(line_no)
for i in range(line_no,line_no+frames3):    
    print(data_file3[i])
    line_split = data_file3[i].split()
    energy_data[k] = round(float(line_split[3]) * 0.04336,4)   #converting kcal/mol to eV
    #print(energy_data[k])
    k = k + 1

# --- cell ---
print(energy_data[4999:5005])

# --- cell ---
file4 = open(dump_400K, 'r')
file5 = open(dump_500K, 'r')
file6 = open(dump_600K, 'r')
data_dump1 = file4.readlines()
data_dump2 = file5.readlines()
data_dump3 = file6.readlines()
#timesteps = np.arange(total_frames)
#for i in range(total_frames):
#    position = list_timestep_positions[i][0]
#    timesteps[i] = 2 * int(data_dump[position])/1000 
#print(timesteps) # in ps

#getting the box dimensions and storing in box array format comptaible with deepMD
print(data_dump1[5])
line_split = data_dump1[5].split()
box_min = round(float(line_split[0]),3)
box_max = round(float(line_split[1]),3)
box_length = box_max - box_min
print(box_min,"      ", box_max,"     ",box_length)
box_data = np.zeros((total_frames,9),dtype=float)

#box_data is in the form of XX XY XZ YX YY YZ ZX ZY ZZ
box_data[:,0] = round(box_length,4)
box_data[:,4] = round(box_length,4)
box_data[:,8] = round(box_length,4)
print(box_data)

# --- cell ---
# getting the forces and coordinates and storing in data format compatible with deepMD
coord_data = np.zeros((total_frames,3 * total_atoms),dtype=float)
force_data = np.zeros((total_frames,3 * total_atoms),dtype=float)

j = 0
for i in range(frames1):
    print("Calculating the data: ", i, " frame of trajectory 1")
    position = list_timestep_positions1[i][0]
    for k in range(total_atoms):      
            line = data_dump1[position + 8 + k]
            line_split = line.split()
            #print(line_split)
            coord_data[j,0 + (3*k)] = round(float(line_split[2]),4)
            coord_data[j,1 + (3*k)] = round(float(line_split[3]),4)
            coord_data[j,2 + (3*k)] = round(float(line_split[4]),4)
            force_data[j,0 + (3*k)] = round(float(line_split[8]) * 0.04336,4)
            force_data[j,1 + (3*k)] = round(float(line_split[9]) * 0.04336,4)
            force_data[j,2 + (3*k)] = round(float(line_split[10]) * 0.04336,4)
            #print(coord_data[i],force_data[i])
    j = j + 1 
           
for i in range(frames2):
    print("Calculating the data: ", i, " frame of trajectory 2")
    position = list_timestep_positions2[i][0]
    for k in range(total_atoms):      
            line = data_dump2[position + 8 + k]
            line_split = line.split()
            #print(line_split)
            coord_data[j,0 + (3*k)] = round(float(line_split[2]),4)
            coord_data[j,1 + (3*k)] = round(float(line_split[3]),4)
            coord_data[j,2 + (3*k)] = round(float(line_split[4]),4)
            force_data[j,0 + (3*k)] = round(float(line_split[8]) * 0.04336,4)
            force_data[j,1 + (3*k)] = round(float(line_split[9]) * 0.04336,4)
            force_data[j,2 + (3*k)] = round(float(line_split[10]) * 0.04336,4)
            #print(coord_data[i],force_data[i])
    j = j + 1 

for i in range(frames3):
    print("Calculating the data: ", i, " frame of trajectory 3")
    position = list_timestep_positions3[i][0]
    for k in range(total_atoms):      
            line = data_dump3[position + 8 + k]
            line_split = line.split()
            #print(line_split)
            coord_data[j,0 + (3*k)] = round(float(line_split[2]),4)
            coord_data[j,1 + (3*k)] = round(float(line_split[3]),4)
            coord_data[j,2 + (3*k)] = round(float(line_split[4]),4)
            force_data[j,0 + (3*k)] = round(float(line_split[8]) * 0.04336,4)
            force_data[j,1 + (3*k)] = round(float(line_split[9]) * 0.04336,4)
            force_data[j,2 + (3*k)] = round(float(line_split[10]) * 0.04336,4)
            #print(coord_data[i],force_data[i])
    j = j + 1     
print(coord_data)
print(energy_data)

# --- cell ---
print(coord_data[4999:5005,:])

# --- cell ---
# shuffle and divide the data into training and validation data
from sklearn import utils
#energy_data,virial_data,force_data,coord_data,box_data = utils.shuffle(energy_data,virial_data,force_data,coord_data,box_data)
energy_data,force_data,coord_data,box_data = utils.shuffle(energy_data,force_data,coord_data,box_data)
print(coord_data)
print(box_data)

# store them into their individual training and validation folders
train_test_ratio = 0.8
train_size = int(total_frames * 0.8)
print(train_size)
test_size = total_frames - train_size
train_energy_data,test_energy_data = energy_data[:train_size],energy_data[train_size:]
#train_virial_data,test_virial_data = virial_data[:train_size],virial_data[train_size:]
train_coord_data,test_coord_data = coord_data[:train_size,:],coord_data[train_size:,:]
train_force_data,test_force_data = force_data[:train_size,:],force_data[train_size:,:]
train_box_data,test_box_data = box_data[:train_size,:],box_data[train_size:,:]

# --- cell ---
np.save(out_folder + '/training_data/set.000/box',train_box_data)
np.save(out_folder + '/training_data/set.000/force',train_force_data)
np.save(out_folder + '/training_data/set.000/energy',train_energy_data)
#np.save('model5_3PE_virial/00.data/training_data/set.000/virial',train_virial_data)
np.save(out_folder + '/training_data/set.000/coord',train_coord_data)
np.save(out_folder + '/validation_data/set.000/box',test_box_data)
np.save(out_folder + '/validation_data/set.000/force',test_force_data)
np.save(out_folder + '/validation_data/set.000/energy',test_energy_data)
#np.save('00.data/validation_data/set.000/virial',test_virial_data)
np.save(out_folder + '/validation_data/set.000/coord',test_coord_data)

# --- cell ---
data_npy = np.load(out_folder + '/training_data/set.000/box.npy')
print(data_npy.shape)
print(data_npy)
#print(data_npy[1,:])
