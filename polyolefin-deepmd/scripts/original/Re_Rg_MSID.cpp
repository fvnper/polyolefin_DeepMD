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
    float*** Rsq_MSID = new float**[total_frames+1];
    float** Rsq_end2end = new float*[total_frames+1];
    float** Rsq_gyration = new float*[total_frames+1];
    for(int i=0;i<total_frames+1;i++)
    {
        x_data[i] = new float*[total_chains+1];
        y_data[i] = new float*[total_chains+1];
        z_data[i] = new float*[total_chains+1];
        Rsq_MSID[i] = new float*[total_chains+1];
	Rsq_end2end[i] = new float[total_chains+1];
        Rsq_gyration[i] = new float[total_chains+1];	
        for(int j=0;j<total_chains+1;j++)
        {
            x_data[i][j] = new float[chain_length+1];
            y_data[i][j] = new float[chain_length+1];
            z_data[i][j] = new float[chain_length+1];
            Rsq_MSID[i][j] = new float[chain_length+1];
        }
    }

    //float Rsq_end2end[total_frames+1][total_chains+1],Rsq_gyration[total_frames+1][total_chains+1];
    //float timeAvg_Rsq_end2end[total_chains+1],timeAvg_Rsq_gyration[total_chains+1],timeAvg_Rsq_MSID[total_chains+1][chain_length+1];
    //float chainAvg_Rsq_end2end[total_frames+1],chainAvg_Rsq_gyration[total_frames+1],chainAvg_Rsq_MSID[total_frames+1][chain_length+1];
    //float Rsq_MSID[total_frames][total_chains+1][chain_length+1];

    for(int i=1;i<=total_frames;i++)
    {   
        //chainAvg_Rsq_end2end[i] = 0;
        //chainAvg_Rsq_gyration[i] = 0;
        for(int j=1;j<=total_chains;j++)
        {
            Rsq_end2end[i][j] = 0;
            Rsq_gyration[i][j] = 0;
            //timeAvg_Rsq_end2end[j] = 0;
            //timeAvg_Rsq_gyration[j] = 0;
            for(int k=1;k<=chain_length;k++)
            {
                x_data[i][j][k] = 0;
                y_data[i][j][k] = 0;
                z_data[i][j][k] = 0;
                Rsq_MSID[i][j][k] = 0;
                //chainAvg_Rsq_MSID[i][k] = 0;
                //timeAvg_Rsq_MSID[j][k] = 0;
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

    //calculating the Re and Rg
    int diff;
    float dx,dy,dz,disp;

    //#pragma omp parallel for 
    for(int i=1;i<=total_frames;i++)
    {
	//#pragma omp parallel for    
        for(int j=1;j<=total_chains;j++)
        {
            //Calculating the end-to-end distance
            dx = x_data[i][j][chain_length] - x_data[i][j][1];
            dy = y_data[i][j][chain_length] - y_data[i][j][1];
            dz = z_data[i][j][chain_length] - z_data[i][j][1];
            Rsq_end2end[i][j] = (pow(dx,2) + pow(dy,2) + pow(dz,2)) * 0.01;

            float sum_rxsq = 0;
            float sum_rysq = 0;
            float sum_rzsq = 0;
            for(int k=1;k<=chain_length;k++)
            {
                for(int l=1;l<=chain_length;l++)
                {
                    dx = x_data[i][j][k] - x_data[i][j][l];
                    sum_rxsq += pow(dx,2);
                    dy = y_data[i][j][k] - y_data[i][j][l];
                    sum_rysq += pow(dy,2);
                    dz = z_data[i][j][k] - z_data[i][j][l];
                    sum_rzsq += pow(dz,2);
                }
            }
            Rsq_gyration[i][j] = ((sum_rxsq + sum_rysq + sum_rzsq) / (2.0 * pow(chain_length,2))) * 0.01;            
        }
    }

    //time averaging
    /*for(int i=1;i<=total_chains;i++)
    {
        for(int j=1;j<=total_frames;j++)
        {
            timeAvg_Rsq_end2end[i] += Rsq_end2end[j][i];
            timeAvg_Rsq_gyration[i] += Rsq_gyration[j][i];
        }
        timeAvg_Rsq_end2end[i] /= total_frames;
        timeAvg_Rsq_gyration[i] /= total_frames;
    }*/
    
    //chain averaging
    /*for(int i=1;i<=total_frames;i++)
    {
        for(int j=1;j<=total_chains;j++)
        {
            chainAvg_Rsq_end2end[i] += Rsq_end2end[i][j];
            chainAvg_Rsq_gyration[i] += Rsq_gyration[i][j];
        }
        timeAvg_Rsq_end2end[i] /= total_chains;
        timeAvg_Rsq_gyration[i] /= total_chains;
    }*/

    //calculating MSID
    for(int i=1;i<=total_frames;i++)
    {
        for(int j=1;j<=total_chains;j++)
        {
            diff = 1;
            while(diff < chain_length)
            {
                float sum_Rsq_MSID = 0;
                for(int k=1;k<=chain_length-diff;k++)
                {
                    dx = x_data[i][j][k] - x_data[i][j][k+diff];
                    dy = y_data[i][j][k] - y_data[i][j][k+diff];
                    dz = z_data[i][j][k] - z_data[i][j][k+diff];
                    sum_Rsq_MSID += pow(dx,2) + pow(dy,2) + pow(dz,2);
                }
                sum_Rsq_MSID /= chain_length-diff;
                Rsq_MSID[i][j][diff] = sum_Rsq_MSID;
                diff += 1;
            }

        }
    }    

    //time averaging of MSID
    /*for(int i=1;i<=total_chains;i++)
    {
        for(int j=1;j<=chain_length-1;j++)
        {
            for(int k=1;k<=total_frames;k++)
            {
                timeAvg_Rsq_MSID[i][j] += Rsq_MSID[k][i][j];
            }
            timeAvg_Rsq_MSID[i][j] /= total_frames;
        }
    }*/
    
    //chain averaging of MSID
    /*for(int i=1;i<=total_frames;i++)
    {
        for(int j=1;j<=chain_length-1;j++)
        {
            for(int k=1;k<=total_chains;k++)
            {
                chainAvg_Rsq_MSID[i][j] += Rsq_MSID[i][k][j];
            }
            chainAvg_Rsq_MSID[i][j] /= total_chains;
        }
    }*/
    
    // write all the data to a file
    string dataxfilename1 = "Rsq_end2end.txt";
    ofstream q1(dataxfilename1.c_str());
    string dataxfilename2 = "Rsq_gyration.txt";
    ofstream q2(dataxfilename2.c_str());     
    string dataxfilename3 = "Rsq_MSID.txt";
    ofstream q3(dataxfilename3.c_str());
    //string dataxfilename4 = "chainAvg_rsq_end2end.txt";
    //ofstream q4(dataxfilename4.c_str());   
    //string dataxfilename5 = "chainAvg_rsq_gyration.txt";
    //ofstream q5(dataxfilename5.c_str());
    //string dataxfilename6 = "chainAvg_rsq_MSID.txt";
    //ofstream q6(dataxfilename6.c_str());   
    for(int i=1;i<=total_frames;i++)
    {
	if(i != 1)
	{
	    q1<<endl;
	    q2<<endl;
            q3<<endl;	    
	}	
        q1<<"TimeStep:  "<<i*timestep<<'\t';       
        q2<<"TimeStep:  "<<i*timestep<<'\t';
        q3<<"TimeStep:  "<<i*timestep<<'\t';
        for(int j=1;j<=total_chains;j++)
        {
                q1<<Rsq_end2end[i][j]<<'\t';
                q2<<Rsq_gyration[i][j]<<'\t';
            for(int k=1;k<=chain_length-1;k++)
            {
                q3<<Rsq_MSID[i][j][k]<<'\t';
            }
        }
    }
return 0;
}
