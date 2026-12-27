# Sample data

Short pieces of original united-atom polyethylene simulations, 20 frames each and 1 ps
apart. They are for trying the scripts and are far too small to train a useful model.

| Files | System | Units | Used by |
|---|---|---|---|
| `polyethylene_{400,500,600}K.dump`, `log.polyethylene_{400,500,600}K` | 3 chains of 22 beads at three temperatures | Å, kcal/mol | `convert_lmp2dpdata.py` |
| `type.raw` | Atom type of each of the 66 beads (all one type) | none | DeePMD training, alongside the converted data |
| `polyethylene_unwrapped.dump` | 10 chains of 50 beads, from the reference simulation in [`01_train_and_simulate`](../examples/01_train_and_simulate) | Å, eV | `Re_Rg_MSID.cpp`, `Diffusion_MSD_COM.cpp` |
