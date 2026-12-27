# Scripts

Research code from the project (2022–2023), plus a Slurm template.

| File | Purpose |
|---|---|
| `convert_lmp2dpdata.py` | Convert LAMMPS trajectories and logs to DeePMD format (notebook export) |
| `original/Re_Rg_MSID.cpp` | End-to-end distance, radius of gyration and internal distances |
| `original/Diffusion_MSD_COM.cpp` | Center-of-mass diffusion |
| `original/Labeling_Exploration.py` | Force disagreement between four models for a single chain, and the frames to keep (notebook export) |
| `job_template.sbatch` | Slurm template for a training run |

- The first three run on the [sample data](../sample_data), from the top folder of the
  repository. For another system, change the settings at the top of the C++ files, or
  the file paths at the top of `convert_lmp2dpdata.py`.
- `convert_lmp2dpdata.py` is written for three trajectories of 66 beads in LAMMPS `real`
  units (kcal/mol), and converts them to eV.
- The C++ programs need unwrapped coordinates sorted by atom ID. Chain sizes are written
  in nm², internal distances and diffusion in Å².
- `Labeling_Exploration.py` needs the full project data.
