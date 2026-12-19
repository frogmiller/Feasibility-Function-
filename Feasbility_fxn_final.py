"""Search ORD datasets for reactions between two reactants and score feasibility.

Feasibility = P * (T_weight * T_norm + Y_weight * Y_norm), where
  P      is the product of per-reactant purchasability factors,
  T_norm is a Gaussian penalty on distance from ambient temperature,
  Y_norm is the reported yield as a fraction.
"""

import math
import os
import sys

from molbloom import buy
from ord_schema.message_helpers import load_message
from ord_schema.proto import dataset_pb2

DEFAULT_ROOT_DIR = "data/"

AMBIENT_TEMP_C = 22.0
TEMP_SIGMA_C = 50.0
KELVIN_OFFSET = 273.15

PURCHASABLE_P = 1.0
UNPURCHASABLE_P = 0.1

# (label, result key, unit suffix), in the order they are printed.
REPORT_FIELDS = [
    ("Temperature", "temperature_C", " °C"),
    ("Yield", "yield_percent", " %"),
    ("Products", "product_smiles", ""),
    ("Feasibility Score", "feasibility_score", ""),
    ("Purchasable", "purchasable_reactants", ""),
    ("P values", "p_values", ""),
]


# --- Extraction from a reaction message --------------------------------------

def has_both_reactants(reaction, smiles1, smiles2):
    """True if both SMILES appear among the reaction's input components."""
    found = {
        identifier.value
        for reaction_input in reaction.inputs.values()
        for component in reaction_input.components
        for identifier in component.identifiers
        if identifier.type == identifier.SMILES
    }
    return smiles1 in found and smiles2 in found


def extract_temperature(reaction):
    """Setpoint temperature in °C, or ambient if none is recorded."""
    if reaction.conditions.HasField("temperature"):
        setpoint = reaction.conditions.temperature.setpoint
        if setpoint.HasField("value"):
            value = setpoint.value
            if setpoint.units == setpoint.KELVIN:
                value -= KELVIN_OFFSET
            return value
    return AMBIENT_TEMP_C


def extract_yield(reaction):
    """First reported percentage yield, or None."""
    for outcome in reaction.outcomes:
        for product in outcome.products:
            for measurement in product.measurements:
                if measurement.type == measurement.YIELD and measurement.HasField("percentage"):
                    return measurement.percentage.value
    return None


def extract_product_smiles(reaction):
    """SMILES of every product across all outcomes."""
    return [
        identifier.value
        for outcome in reaction.outcomes
        for product in outcome.products
        for identifier in product.identifiers
        if identifier.type == identifier.SMILES
    ]


# --- Scoring -----------------------------------------------------------------

def normalize_temperature(temp_c, sigma=TEMP_SIGMA_C):
    """Gaussian weight in [0, 1], peaking at ambient temperature."""
    deviation = 0 if temp_c is None else float(temp_c) - AMBIENT_TEMP_C
    return math.exp(-(deviation ** 2) / (2 * sigma ** 2))


def normalize_yield(yield_percent):
    """Yield as a fraction, or None if unknown."""
    return None if yield_percent is None else float(yield_percent) / 100


def feasibility_score(p_values, t_norm, y_norm, t_weight=1, y_weight=1):
    """Combined score, or None when the yield is unknown."""
    if y_norm is None:
        return None
    t_norm = 0 if t_norm is None else t_norm
    return math.prod(p_values) * (t_weight * t_norm + y_weight * y_norm)


# --- Search ------------------------------------------------------------------

def search_reactions(root_dir, smiles1, smiles2):
    """Scan every .pb.gz dataset under root_dir for reactions using both reactants."""
    purchasable1 = buy(smiles1)
    purchasable2 = buy(smiles2)
    p_values = [
        PURCHASABLE_P if purchasable1 else UNPURCHASABLE_P,
        PURCHASABLE_P if purchasable2 else UNPURCHASABLE_P,
    ]

    matches = []
    for dirpath, _, filenames in os.walk(root_dir):
        for filename in filenames:
            if not filename.endswith(".pb.gz"):
                continue
            path = os.path.join(dirpath, filename)
            try:
                dataset = load_message(path, dataset_pb2.Dataset)
            except Exception as exc:
                print(f"Failed to parse {path}: {exc}", file=sys.stderr)
                continue

            for reaction in dataset.reactions:
                if not has_both_reactants(reaction, smiles1, smiles2):
                    continue
                temp_c = extract_temperature(reaction)
                yield_percent = extract_yield(reaction)
                score = feasibility_score(
                    p_values,
                    normalize_temperature(temp_c),
                    normalize_yield(yield_percent),
                )
                matches.append({
                    "reaction_id": reaction.reaction_id,
                    "temperature_C": temp_c,
                    "yield_percent": yield_percent,
                    "product_smiles": extract_product_smiles(reaction),
                    "feasibility_score": score,
                    "purchasable_reactants": {
                        "reactant1": purchasable1,
                        "reactant2": purchasable2,
                    },
                    "p_values": p_values,
                })
    return matches


# --- Reporting ---------------------------------------------------------------

def print_reaction(entry):
    """Print one reaction entry as a short block."""
    print(f"Reaction ID: {entry['reaction_id']}")
    for label, key, unit in REPORT_FIELDS:
        print(f"  {label}: {entry[key]}{unit}")
    print("-" * 40)


def run_feasibility(smiles1, smiles2, root_dir=DEFAULT_ROOT_DIR):
    """Search for reactions between two SMILES strings and print each result."""
    for entry in search_reactions(root_dir, smiles1, smiles2):
        print_reaction(entry)


if __name__ == "__main__":
    SMILES1 = "NC1=CC=C(C=C1)S(=O)(=O)NC1=NC(=NC(=C1)NCCC)NCCC"
    SMILES2 = "Cl"
    run_feasibility(SMILES1, SMILES2)
