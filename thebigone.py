from ranker2 import search_reactions

def run_feasibility(smiles1, smiles2, root_dir="data/"):
    results = search_reactions(root_dir, smiles1, smiles2)

    for entry in results:
        print(f"Reaction ID: {entry['reaction_id']}")
        print(f"  Temperature: {entry['temperature_C']} °C")
        print(f"  Yield: {entry['yield_percent']} %")
        print(f"  Products: {entry['product_smiles']}")
        print(f"  Feasibility Score: {entry['feasibility_score']}")
        print(f"  Purchasable: {entry['purchasable_reactants']}")
        print(f"  P values: {entry['p_values']}")
        print("-" * 40)


smiles1 = "NC1=CC=C(C=C1)S(=O)(=O)NC1=NC(=NC(=C1)NCCC)NCCC"
smiles2 = "Cl"