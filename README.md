# Reaction Feasibility Search

`Feasibility_fxn_final.py` looks through the [Open Reaction Database (ORD)](https://github.com/Open-Reaction-Database/ord-data) for reactions that use two given reactants, then gives each match a simple feasibility score. The score combines how close the reaction temperature is to ambient, the reported yield, and whether the reactants can be bought.

## Requirements

- Python 3.11 or newer (required by recent `ord-schema` releases)
- [`ord-schema`](https://pypi.org/project/ord-schema/), to read ORD protobuf files
- [`molbloom`](https://pypi.org/project/molbloom/), to check whether a compound is purchasable
- A local copy of the ORD data (see below)

```bash
pip install ord-schema molbloom
```

## Getting the data

The ORD datasets are stored with [Git LFS](https://git-lfs.github.com), so install Git LFS **before** cloning:

```bash
git lfs install
git clone https://github.com/Open-Reaction-Database/ord-data.git
```

The datasets are the compressed protobuf files (`*.pb.gz`) in the repository's `data/` directory. The script walks the whole directory tree under the root you give it and reads every `.pb.gz` file it finds. By default it looks in `data/` relative to where you run it, so either run it from inside the `ord-data` clone or pass a different `root_dir`.

## Usage

### Command line

Edit the two SMILES strings at the bottom of `thebigone.py`, then run:

```bash
python thebigone.py
```

### From Python

```python
from thebigone import run_feasibility, search_reactions

# Print a report
run_feasibility("CCO", "Cl", root_dir="path/to/ord-data/data/")

# Or get the raw results as a list of dicts
results = search_reactions("path/to/ord-data/data/", "CCO", "Cl")
best = max(
    (r for r in results if r["feasibility_score"] is not None),
    key=lambda r: r["feasibility_score"],
)
```

### Example output

```
Reaction ID: ord-1234abcd
  Temperature: 99.0 °C
  Yield: 80.0 %
  Products: ['CCCl']
  Feasibility Score: 0.1106
  Purchasable: {'reactant1': False, 'reactant2': True}
  P values: [0.1, 1.0]
----------------------------------------
```

## How it works

1. **Purchasability.** Each reactant is checked with `molbloom.buy`. A purchasable reactant gets a factor of `1.0`, and any other gets `0.1`. These two factors are the `p_values`.
2. **Matching.** A reaction matches only if both SMILES strings appear among its input components.
3. **Extraction.** For each matching reaction the script reads:
   - the temperature setpoint, converted to °C (22 °C is assumed if none is recorded);
   - the first reported percentage yield (`None` if there isn't one);
   - the SMILES of all products.
4. **Scoring.**

   ```
   T_norm = exp( -(T - 22)^2 / (2 * 50^2) )
   Y_norm = yield_percent / 100
   score  = P * (T_norm + Y_norm)        where P = product of p_values
   ```

   If a reaction has no reported yield, its score is `None`.

The weights and constants (ambient temperature, temperature sigma, purchasability factors, and the temperature and yield weights) are named at the top of `thebigone.py` and in the `feasibility_score` signature, so they are easy to change.

## Result fields

| Key | Meaning |
| --- | --- |
| `reaction_id` | ORD reaction identifier |
| `temperature_C` | Setpoint temperature in °C, or 22.0 if not recorded |
| `yield_percent` | First reported percentage yield, or `None` |
| `product_smiles` | List of product SMILES |
| `feasibility_score` | Score described above, or `None` without a yield |
| `purchasable_reactants` | `{"reactant1": bool, "reactant2": bool}` |
| `p_values` | The two purchasability factors |

## Limitations

- **SMILES matching is exact string comparison.** `OCC` and `CCO` describe the same molecule but will not match each other. Use the same SMILES form the dataset uses, or canonicalize both sides first (for example with RDKit).
- Each reactant must be listed as a SMILES identifier in the reaction's inputs. Reactions that identify a compound only by name or another identifier won't match.
- Every dataset file is loaded on each search, so searching the full ORD can take a while.
- A file that can't be parsed is reported on stderr and skipped. The search continues with the rest.
- The score is a rough ranking heuristic. It is not a prediction that a reaction will work.
