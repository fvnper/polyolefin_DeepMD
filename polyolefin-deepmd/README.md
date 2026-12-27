# Machine-learned interaction potentials for polyethylene

The goal of this project was to develop machine-learned (ML) potentials for polyolefins,
the family of plastics that includes polyethylene. An ML potential is a neural network
that learns the forces between atoms from reference simulations, and can then run
simulations of its own.

This repository shows the workflow for polyethylene: training Deep Potential (DeePMD)
models, running molecular dynamics with them, and improving them with active learning.

<img src="images/polyethylene_snapshot.png" width="360" alt="United-atom polyethylene chains in a periodic simulation box">

*United-atom polyethylene. Image from an APS 2023 poster.*

**Surbhi Kumari**, graduate research at Georgia Tech, 2022–2023, presented in part at
APS 2023.

**My role:** this was my own project, supervised by Prof. Thomas E. Gartner III. I carried
out the full workflow, from the reference simulations and data preparation to model
training, active learning and analysis.

**This repository shows selected workflow examples from a larger project on
polyolefins.** It contains representative inputs, code, one trained model and small
data samples. Results and full datasets are not included. The examples were compiled
in 2026.

## Main finding

Low force error is not enough to judge a model. It is also important to validate the
model in new simulations and assess their stability, not just minimize its force errors.

## Workflow

```
Reference MD ──> Convert data ──> Train DeePMD ──> Run DeePMD MD ──> Analyze chains
  (LAMMPS)         (Python)       (GPU, Slurm)        (LAMMPS)           (C++)
                                       ^                 │
                                       │                 v
                                   Add frames <── Relabel <── Compare 4 models
                                                 (LAMMPS rerun)    (Python)
```

| Step | Where to look |
|---|---|
| 1. Reference simulation with a classical force field | [`in.TraPPE`](examples/01_train_and_simulate/reference_md/in.TraPPE) |
| 2. Convert trajectories to training data | [`convert_lmp2dpdata.py`](scripts/convert_lmp2dpdata.py) |
| 3. Train a model | [`input.json`](examples/01_train_and_simulate/training/input.json), [Slurm template](scripts/job_template.sbatch) |
| 4. Run dynamics with the model | [`in.lammps`](examples/01_train_and_simulate/deepmd_md/in.lammps), [`graph.pb`](examples/01_train_and_simulate/model/graph.pb) |
| 5. Active learning over two retraining rounds | [`02_active_learning`](examples/02_active_learning) |
| 6. Chain size and diffusion | [`Re_Rg_MSID.cpp`](scripts/original/Re_Rg_MSID.cpp), [`Diffusion_MSD_COM.cpp`](scripts/original/Diffusion_MSD_COM.cpp) |

## Try it

These commands run on the included samples, from the top folder of the repository.

```bash
conda env create -f environment.yml && conda activate polyolefin-deepmd

# LAMMPS trajectories -> DeePMD training data (file paths are set at the top of the script)
mkdir -p converted/training_data/set.000 converted/validation_data/set.000
python scripts/convert_lmp2dpdata.py
cp sample_data/type.raw converted/training_data/      # atom types, needed by DeePMD
cp sample_data/type.raw converted/validation_data/

# End-to-end distance, radius of gyration and internal distances -> Rsq_*.txt
g++ -O2 scripts/original/Re_Rg_MSID.cpp -o chain_size && ./chain_size

# Diffusion of the chain centers of mass -> msd_allchains_com.txt
g++ -O2 scripts/original/Diffusion_MSD_COM.cpp -o diffusion && ./diffusion
```

Training and simulation also need DeePMD-kit (v2.0.3 was used) and LAMMPS with the
DeePMD plugin.

## Repository guide

| Path | Contents |
|---|---|
| [`examples/01_train_and_simulate`](examples/01_train_and_simulate) | One melt from reference simulation to trained model |
| [`examples/02_active_learning`](examples/02_active_learning) | Inputs for the starting models and two retraining rounds |
| [`scripts`](scripts) | Research code (2022–2023) and a Slurm template |
| [`sample_data`](sample_data) | Short polyethylene trajectories for the commands above |

## Note on the inputs

The reference inputs are kept as originally run. The second and fourth torsion
coefficients have the wrong sign, so the force field favors folded chains instead of
straight ones. The trained models learned this too, so their chain shapes are not
realistic. For new work, use the corrected line:

```
dihedral_coeff  1 0.08694 -0.173787 0.0117 0.27245256 0.0
```

**Tools:** Python, NumPy, C++, LAMMPS, DeePMD-kit, Slurm.
