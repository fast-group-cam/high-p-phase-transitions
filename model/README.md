# MACE Model

This folder contains the final MACE machine-learning potential used in this work, along with its corresponding training script and the EDDPs employed in the explicit confinement simulations.

- `h2o_mace.model`  
  Final trained MACE model.

- `run_mace_train.sh`  
  Training script used to generate the model.

- `CHOF`  
  Directory containing the EDDPs.

The final model was obtained through an iterative training procedure. At each stage, the current model was used to sample increasingly challenging high-pressure configurations, which were then relabelled with DFT and added to the training set. The production model uses an invariant MACE architecture with 128 scalar feature channels.
