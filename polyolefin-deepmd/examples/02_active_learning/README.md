# Active learning

Inputs for a polyethylene melt of 20 united-atom chains with 22 beads each
(440 atoms). The approach follows DP-GEN: train several models, look for structures
where they disagree, relabel them and retrain.

1. **Train** four models that differ in their random seed.
2. **Explore** by running LAMMPS with a DeePMD model. The `start` and `retraining1`
   inputs load all four models and write their disagreement to a file.
3. **Relabel** frames with the reference force field, using LAMMPS `rerun`.
4. **Retrain** with the new frames added to the original data.

| Path | Contents |
|---|---|
| `training/{start,retraining1,retraining2}/` | Training input for one of the four models |
| `md/{start,retraining1,retraining2}/` | Exploration input and starting structure |
| `labeling/in.TraPPE_rerun` | Relabeling input, shown for 800 K |

The project's code for measuring disagreement is in
[`Labeling_Exploration.py`](../../scripts/original/Labeling_Exploration.py).
It was written for a single 22-bead chain, not for this melt.

**Not included:** the trained models (`graph_*.pb`), the training data, and the structure
file and trajectory that the relabeling input reads. These inputs show the setup and
cannot be run as they are.

**If you reuse these inputs**

- Set an upper force limit when adding frames. Some frames added here had overlapping
  atoms and extreme forces, and the second round did not improve on the first.
- Increase `sel`. The value of 22 is below the number of neighbors DeePMD reported.
- Use one cutoff throughout. Relabeling used 5 Å, while the reference inputs used 12 Å.
- Correct the torsion coefficients, which have a
  [sign error](../../README.md#note-on-the-inputs).
