#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <math.h>
#include <cmath>
#include <unistd.h>
#include <cstdlib>

using namespace std;

// ---------------- settings: change these for your system ----------------
const string filename = "sample_data/polyethylene_unwrapped.dump";  // unwrapped LAMMPS dump
const int total_frames = 20;   // number of frames in the file
const int total_chains = 10;   // number of chains
const int chain_length = 50;   // beads per chain
const float box_length = 2 * 13.44;             // box side, in Angstrom
const float box_volume = pow(box_length,3);
const int timestep = 1;        // time between frames, in ps
// ------------------------------------------------------------------------

int main()
{
    ifstream infile(filename.c_str());
    if(infile.is_open())
    {
        cout<<filename<<" is open!"<<endl;
    }
    else
    {
        cout<<"error: cannot open "<<filename<<endl;
        return 1;
    }

    // define the arrays for saving the trajectories
    float*** x_data = new float**[total_frames+1];
    float*** y_data = new float**[total_frames+1];
    float*** z_data = new float**[total_frames+1];
    float** x_com = new float*[total_frames+1];
    float** y_com = new float*[total_frames+1];
    float** z_com = new float*[total_frames+1];
    float** count_data = new float*[total_frames+1];
    float** sq_disp = new float*[total_frames+1];
    float** avg_sq_disp = new float*[total_frames+1];
    for(int i=0;i<total_frames+1;i++)
    {
        x_data[i] = new float*[total_chains+1];
        y_data[i] = new float*[total_chains+1];
        z_data[i] = new float*[total_chains+1];
        x_com[i] = new float[total_chains+1];
        y_com[i] = new float[total_chains+1];
        z_com[i] = new float[total_chains+1];
        count_data[i] = new float[total_chains+1];
        sq_disp[i] = new float[total_chains+1];
        avg_sq_disp[i] = new float[total_chains+1];
        for(int j=0;j<total_chains+1;j++)
        {
            x_data[i][j] = new float[chain_length+1];
            y_data[i][j] = new float[chain_length+1];
            z_data[i][j] = new float[chain_length+1];
        }
    }
    
    for(int i=0;i<=total_frames;i++)
    {
        for(int j=0;j<=total_chains;j++)
        {
            x_com[i][j] = 0;
            y_com[i][j] = 0;
            z_com[i][j] = 0;
            count_data[i][j] = 0;
            sq_disp[i][j] = 0;
            avg_sq_disp[i][j] = 0;
            for(int k=0;k<=chain_length;k++)
            {
                x_data[i][j][k] = 0;
                y_data[i][j][k] = 0;
                z_data[i][j][k] = 0;
            }
        }
    }

    string line;
    float tmp;

    //read the positions from the trajectory file
    for(int i=1;i<=total_frames;i++)
    {
        for(int j=1;j<=9;j++)
        {
            getline(infile,line);
            //cout<<line<<endl;
        }
        for(int j=1;j<=total_chains;j++)
        {
            for(int k=1;k<=chain_length;k++)
            {
                getline(infile,line);
                istringstream is(line);
                is>>tmp>>tmp>>x_data[i][j][k]>>y_data[i][j][k]>>z_data[i][j][k]>>tmp>>tmp>>tmp;
                if(i==total_frames)
                {
                    cout<<x_data[i][j][k]<<"   "<<y_data[i][j][k]<<"    "<<z_data[i][j][k]<<endl;
                }                
            }
        }
    }
    
    cout<<"Reading the positions done!!!"<<endl;

    //calculating the COM of each chain at each time frame
    for(int i=1;i<=total_frames;i++)
    {
        for(int j=1;j<=total_chains;j++)
        {
            float sumx = 0;
            float sumy = 0;
            float sumz = 0;
            for(int k=1;k<=chain_length;k++)
            {
                sumx += x_data[i][j][k];
                sumy += y_data[i][j][k];
                sumz += z_data[i][j][k];
            }
            x_com[i][j] = sumx/chain_length;
            y_com[i][j] = sumy/chain_length;
            z_com[i][j] = sumz/chain_length;
	    cout<<x_com[i][j]<<'\t'<<y_com[i][j]<<'\t'<<z_com[i][j]<<endl;
        }
    } 

    cout<<"Calculated the COM for all the chains!!!"<<endl;

    //calculating the mean-square displacement
    int diff;
    float dx,dy,dz,disp;

    #pragma omp parallel for private(diff,dx,dy,dz,disp)
    for(int i=1;i<=total_chains;i++)
    {
        cout<<i<<endl;
        //#pragma omp parallel for
        for(int k=1;k<=int(total_frames/2);k++)
        {
            for(int l=k;l<=total_frames;l++)
            {
                diff = l-k;
                //cout<<diff<<endl;
                if(diff<=(total_frames * 0.5))
                {
                    count_data[diff][i] += 1;
                    dx = x_com[k][i] - x_com[l][i];
                    dy = y_com[k][i] - y_com[l][i];
                    dz = z_com[k][i] - z_com[l][i];
                    disp = pow(dx,2) + pow(dy,2) + pow(dz,2);
                    sq_disp[diff][i] += disp;
                }
            }
        }
    }

    for(int i=1;i<=total_chains;i++)
    {
        for(int k=0;k<=int(total_frames/2);k++)
        {
            avg_sq_disp[k][i] = sq_disp[k][i]/count_data[k][i];
            cout<<count_data[k][i]<<endl;		
        }
    }
    
    // write the data to a file
    string dataxfilename = "msd_allchains_com.txt";
    ofstream q(dataxfilename.c_str());      
    for(int i=0;i<=total_frames/2;i++)
    {
        q<<endl;
        q<<"Tau:  "<<i*timestep<<'\t';
        for(int j=1;j<=total_chains;j++)
        {
                q<<avg_sq_disp[i][j]<<'\t';
        }
    }
return 0;
}
