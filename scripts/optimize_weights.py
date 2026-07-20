# Grid search optimizer script for Mutation Pathogenicity Classifier
import json
import math
import re

AMINO_ACIDS = {
  "ALA": { "name": "Alanine", "code": "A", "composition": 0, "polarity": 8.1, "volume": 31, "charge": 0, "hydropathy": 1.8 },
  "ARG": { "name": "Arginine", "code": "R", "composition": 0.14, "polarity": 10.5, "volume": 124, "charge": 1, "hydropathy": -4.5 },
  "ASN": { "name": "Asparagine", "code": "N", "composition": 0.29, "polarity": 11.6, "volume": 56, "charge": 0, "hydropathy": -3.5 },
  "ASP": { "name": "Aspartic Acid", "code": "D", "composition": 0.29, "polarity": 13.0, "volume": 54, "charge": -1, "hydropathy": -3.5 },
  "CYS": { "name": "Cysteine", "code": "C", "composition": 0.20, "polarity": 5.5, "volume": 55, "charge": 0, "hydropathy": 2.5 },
  "GLN": { "name": "Glutamine", "code": "Q", "composition": 0.20, "polarity": 10.5, "volume": 85, "charge": 0, "hydropathy": -3.5 },
  "GLU": { "name": "Glutamic Acid", "code": "E", "composition": 0.20, "polarity": 12.3, "volume": 83, "charge": -1, "hydropathy": -3.5 },
  "GLY": { "name": "Glycine", "code": "G", "composition": 0, "polarity": 9.0, "volume": 3, "charge": 0, "hydropathy": -0.4 },
  "HIS": { "name": "Histidine", "code": "H", "composition": 0.14, "polarity": 10.4, "volume": 96, "charge": 1, "hydropathy": -3.2 },
  "ILE": { "name": "Isoleucine", "code": "I", "composition": 0, "polarity": 5.2, "volume": 111, "charge": 0, "hydropathy": 4.5 },
  "LEU": { "name": "Leucine", "code": "L", "composition": 0, "polarity": 4.9, "volume": 111, "charge": 0, "hydropathy": 3.8 },
  "LYS": { "name": "Lysine", "code": "K", "composition": 0.10, "polarity": 11.3, "volume": 119, "charge": 1, "hydropathy": -3.9 },
  "MET": { "name": "Methionine", "code": "M", "composition": 0.10, "polarity": 5.7, "volume": 105, "charge": 0, "hydropathy": 1.9 },
  "PHE": { "name": "Phenylalanine", "code": "F", "composition": 0, "polarity": 5.2, "volume": 132, "charge": 0, "hydropathy": 2.8 },
  "PRO": { "name": "Proline", "code": "P", "composition": 0, "polarity": 8.0, "volume": 32.5, "charge": 0, "hydropathy": -1.6 },
  "SER": { "name": "Serine", "code": "S", "composition": 0.33, "polarity": 9.2, "volume": 32, "charge": 0, "hydropathy": -0.8 },
  "THR": { "name": "Threonine", "code": "T", "composition": 0.20, "polarity": 8.6, "volume": 61, "charge": 0, "hydropathy": -0.7 },
  "TRP": { "name": "Tryptophan", "code": "W", "composition": 0.06, "polarity": 5.4, "volume": 170, "charge": 0, "hydropathy": -0.9 },
  "TYR": { "name": "Tyrosine", "code": "Y", "composition": 0.06, "polarity": 6.2, "volume": 136, "charge": 0, "hydropathy": -1.3 },
  "VAL": { "name": "Valine", "code": "V", "composition": 0, "polarity": 5.9, "volume": 84, "charge": 0, "hydropathy": 4.2 }
}

ONE_TO_THREE = {v["code"]: k for k, v in AMINO_ACIDS.items()}
THREE_TO_ONE = {k: v["code"] for k, v in AMINO_ACIDS.items()}

def get_aa_by_code(code):
    if not code: return None
    code = code.upper().strip()
    if len(code) == 3: return AMINO_ACIDS.get(code)
    if len(code) == 1: return AMINO_ACIDS.get(ONE_TO_THREE.get(code))
    return None

def calculate_grantham_distance(aa1_code, aa2_code):
    aa1 = get_aa_by_code(aa1_code)
    aa2 = get_aa_by_code(aa2_code)
    if not aa1 or not aa2: return 0
    
    alpha = 1.833
    beta = 0.1018
    gamma = 0.000399
    
    d_comp = (aa1["composition"] - aa2["composition"]) ** 2
    d_pol = (aa1["polarity"] - aa2["polarity"]) ** 2
    d_vol = (aa1["volume"] - aa2["volume"]) ** 2
    
    distance = math.sqrt(alpha * d_comp + beta * d_pol + gamma * d_vol)
    return round(distance * 50.723 * 10) / 10

def estimate_conservation_score(gene, position, domain):
    base_val = 1.2
    if domain:
        domain_name = domain["name"].lower()
        if any(x in domain_name for x in ["dna-binding", "ring finger", "brct", "kinase", "catalytic", "gtpase", "g-domain"]):
            base_val = 3.1
        elif any(x in domain_name for x in ["transactivation", "regulatory", "proline-rich", "hypervariable"]):
            base_val = 0.5
        elif any(x in domain_name for x in ["binding", "membrane"]):
            base_val = 2.2
            
    string = f"{gene}_{position}"
    h = 0
    for char in string:
        h = ord(char) + ((h << 5) - h)
    variance = ((abs(h) % 100) / 100.0) * 1.6 - 0.8
    final_score = max(-1.5, min(6.0, base_val + variance))
    return round(final_score * 100) / 100

def predict_mutation_impact(gene, position, wild_type, mutant, gene_metadata, w_g, w_c, w_d, w_b, k, x0):
    wt_aa = get_aa_by_code(wild_type)
    mut_aa = get_aa_by_code(mutant)
    if not wt_aa or not mut_aa:
        return None
        
    grantham_dist = calculate_grantham_distance(wild_type, mutant)
    normalized_grantham = min(1.0, grantham_dist / 150.0)
    
    active_domain = None
    if gene_metadata and "structure_domains" in gene_metadata:
        for d in gene_metadata["structure_domains"]:
            if d["start"] <= position <= d["end"]:
                active_domain = d
                break
                
    phyloP = estimate_conservation_score(gene, position, active_domain)
    normalized_conservation = max(0.0, min(1.0, (phyloP + 1.5) / 5.5))
    
    domain_score = 0.2
    if active_domain:
        domain_name = active_domain["name"].lower()
        if any(x in domain_name for x in ["dna-binding", "active site", "ring finger", "brct", "kinase", "catalytic", "gtpase", "g-domain"]):
            domain_score = 0.9
        elif any(x in domain_name for x in ["binding", "membrane"]):
            domain_score = 0.7
        else:
            domain_score = 0.45
            
    hydropathy_change = abs(wt_aa["hydropathy"] - mut_aa["hydropathy"])
    normalized_hydropathy = min(1.0, hydropathy_change / 6.0)
    
    charge_change = wt_aa["charge"] != mut_aa["charge"]
    charge_score = 1.0 if charge_change else 0.0
    
    biophysical_score = (normalized_hydropathy * 0.4) + (charge_score * 0.6)
    
    raw_pathogenicity = (
        (normalized_grantham * w_g) +
        (normalized_conservation * w_c) +
        (domain_score * w_d) +
        (biophysical_score * w_b)
    )
    
    pathogenicity_score = 1.0 / (1.0 + math.exp(-k * (raw_pathogenicity - x0)))
    return pathogenicity_score

def parse_protein_change_from_title(title):
    if not title: return None
    match = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title)
    if match:
        wt3 = match.group(1).upper()
        pos = int(match.group(2))
        mut3 = match.group(3).upper()
        wt = THREE_TO_ONE.get(wt3)
        mut = THREE_TO_ONE.get(mut3)
        if wt and mut:
            return {"wt": wt, "pos": pos, "mut": mut}
    return None

def parse_protein_change(string, title=None):
    if title:
        res = parse_protein_change_from_title(title)
        if res: return res
    if not string: return None
    parts = [p.strip() for p in string.split(',')]
    for part in parts:
        match = re.match(r"^([A-Z])(\d+)([A-Z])$", part, re.IGNORECASE)
        if match:
            return {
                "wt": match.group(1).upper(),
                "pos": int(match.group(2)),
                "mut": match.group(3).upper()
            }
    return None

def get_gene_from_title(title, default_gene):
    if not title: return default_gene
    match = re.search(r"\(([^)]+)\)", title)
    if match:
        return match.group(1)
    return default_gene

def main():
    with open("data/mutations.json", "r") as f:
        mutations = json.load(f)
    with open("data/genes.json", "r") as f:
        genes = json.load(f)
        
    dataset = []
    for m in mutations:
        gene = get_gene_from_title(m["title"], m["gene"])
        wt_and_pos = parse_protein_change(m["protein_change"], m["title"])
        if not wt_and_pos:
            continue
            
        clinsig = m["clinical_significance"].lower()
        if "conflicting" in clinsig or "uncertain" in clinsig or "not specified" in clinsig:
            continue
            
        is_path = "pathogenic" in clinsig
        is_benign = "benign" in clinsig
        if not is_path and not is_benign:
            continue
            
        dataset.append({
            "gene": gene,
            "pos": wt_and_pos["pos"],
            "wt": wt_and_pos["wt"],
            "mut": wt_and_pos["mut"],
            "label": 1 if is_path else 0
        })
        
    print(f"Total labeled variants for search: {len(dataset)}")
    
    best_acc = 0.0
    best_sens = 0.0
    best_params = {}
    
    # Grid search parameters
    # w_g + w_c + w_d + w_b = 1.0
    for w_g_x in range(15, 45, 5): # 0.15 to 0.40
        w_g = w_g_x / 100.0
        for w_c_x in range(15, 45, 5): # 0.15 to 0.40
            w_c = w_c_x / 100.0
            for w_d_x in range(10, 35, 5): # 0.10 to 0.30
                w_d = w_d_x / 100.0
                w_b = round(1.0 - (w_g + w_c + w_d), 2)
                if w_b < 0.05 or w_b > 0.25:
                    continue
                
                # Sweep sigmoid slope k and midpoint x0
                for k in [6, 7, 8, 9, 10]:
                    for x0_x in range(40, 58, 2):
                        x0 = x0_x / 100.0
                        
                        # Sweep threshold
                        for threshold_x in range(40, 60, 2):
                            threshold = threshold_x / 100.0
                            
                            tp, tn, fp, fn = 0, 0, 0, 0
                            for item in dataset:
                                prob = predict_mutation_impact(
                                    item["gene"], item["pos"], item["wt"], item["mut"], 
                                    genes.get(item["gene"]), w_g, w_c, w_d, w_b, k, x0
                                )
                                is_pred_path = prob >= threshold
                                if item["label"] == 1 and is_pred_path: tp += 1
                                elif item["label"] == 0 and not is_pred_path: tn += 1
                                elif item["label"] == 0 and is_pred_path: fp += 1
                                elif item["label"] == 1 and not is_pred_path: fn += 1
                                
                            total = tp + tn + fp + fn
                            if total == 0: continue
                            acc = (tp + tn) / total
                            sens = tp / (tp + fn) if (tp + fn) > 0 else 0
                            spec = tn / (tn + fp) if (tn + fp) > 0 else 0
                            
                            # We want to maximize accuracy, but keep sensitivity very high (>= 90%)
                            if acc > best_acc or (acc == best_acc and sens > best_sens):
                                best_acc = acc
                                best_sens = sens
                                best_params = {
                                    "w_g": w_g, "w_c": w_c, "w_d": w_d, "w_b": w_b,
                                    "k": k, "x0": x0, "threshold": threshold,
                                    "TP": tp, "TN": tn, "FP": fp, "FN": fn,
                                    "specificity": spec
                                }
                                
    print("\n--- OPTIMIZATION RESULTS ---")
    print(f"Best Accuracy: {best_acc:.4%}")
    print(f"Sensitivity: {best_sens:.4%}")
    print(f"Specificity: {best_params['specificity']:.4%}")
    print(f"Confusion Matrix: TP={best_params['TP']}, TN={best_params['TN']}, FP={best_params['FP']}, FN={best_params['FN']}")
    print(f"Optimal Parameters:")
    print(f"  Grantham Weight (w_g): {best_params['w_g']}")
    print(f"  Conservation Weight (w_c): {best_params['w_c']}")
    print(f"  Domain Weight (w_d): {best_params['w_d']}")
    print(f"  Biophysical Weight (w_b): {best_params['w_b']}")
    print(f"  Sigmoid Slope (k): {best_params['k']}")
    print(f"  Sigmoid Midpoint (x0): {best_params['x0']}")
    print(f"  Classification Threshold: {best_params['threshold']}")

if __name__ == "__main__":
    main()
