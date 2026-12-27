# Train a model and run it

A polyethylene melt of 10 united-atom chains with 50 beads each (500 atoms).

| Path | Contents |
|---|---|
| `reference_md/` | LAMMPS input and structure for the 1 ns reference simulation at 410 K |
| `training/input.json` | DeePMD training input: 6 Å cutoff, 1,000,000 steps |
| `model/graph.pb` | The trained model |
| `deepmd_md/` | LAMMPS input and structure for a 1 ns simulation with the model at 400 K |

The model was trained on three polyethylene systems, including this one. The training
data is not included, so the paths in `input.json` need to be changed.

To run the simulation, copy `model/graph.pb` into `deepmd_md/` and start LAMMPS there:

```bash
lmp -in in.lammps
```

The reference torsion coefficients have a [sign error](../../README.md#note-on-the-inputs).
