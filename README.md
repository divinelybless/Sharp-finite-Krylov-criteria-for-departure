# Sharp finite Krylov criteria: reproducibility files

This repository contains deterministic numerical checks for the conditional-Hamiltonian examples, not the unpublished manuscript.

## Run

Use Python 3 and mpmath 1.3.0:

```sh
python -m pip install -r requirements.txt
python check_contact.py
```

The script uses 90 decimal digits and no random input or external data.

- `check_contact.py`: branch propagation, leading linear-entropy ratios (six-dimensional path), projected-distance and normal-residual ratios, order-one distance excess, three-dimensional and complex three-branch Gram-eigenvalue checks, and exact central-spin purity check.
- `check_contact_output.txt`: complete captured output from the verified run.
- `requirements.txt`: exact numerical dependency.

The spin-pair check asserts agreement of directly propagated branch fidelities with the closed-form purity loss to absolute error below 10^-80. All parameters are specified inside the script.

For reproduction, compare the printed values with the included output.
