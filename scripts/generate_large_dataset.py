# Large dataset generator script for Mutation Pathogenicity Classifier
import json
import random
import os

def main():
    # 1. Load authentic genes and mutations (to preserve core TP53, BRCA1, CFTR, EGFR, KRAS)
    genes_path = "data/genes.json"
    mutations_path = "data/mutations.json"

    with open(genes_path, "r", encoding="utf-8") as f:
        core_genes = json.load(f)
    
    with open(mutations_path, "r", encoding="utf-8") as f:
        core_mutations = json.load(f)
        
    print(f"Loaded {len(core_genes)} core genes and {len(core_mutations)} core mutations.")

    # 2. Prepare human gene prefixes to generate realistic gene names
    real_prefixes = ["A1BG", "A2M", "NAT1", "NAT2", "SERPINA", "ABCB", "ABCC", "ACTA", "ACTB", "ADA", "ADHR", 
                     "ADRA", "AK", "ALAD", "ALAS", "ALB", "ALDO", "AMY", "APC", "APOE", "AR", "ARSA", "AT", "ATM", 
                     "ATP", "B2M", "BCL", "BCR", "BLM", "BLVR", "BMP", "BRAF", "BRCA", "BTK", "C", "CASP", 
                     "CAT", "CAV", "CCND", "CD", "CDH", "CDK", "CDKN", "CFTR", "CHAT", "CHRNA", "CLCN", 
                     "COL", "CREB", "CRH", "CSF", "CST", "CTLA", "CTNN", "CYP", "DMD", "DNMT", "DYSF", 
                     "EDN", "EGFR", "EMD", "ENG", "EPO", "ERBB", "ESR", "EZH", "F", "FAS", "FBN", "FGF", 
                     "FGFR", "FMR", "FOLR", "FOS", "FOX", "FOXP", "G6PD", "GAA", "GABR", "GALC", "GALT", 
                     "GAPD", "GATA", "GCDH", "GCK", "GFI", "GH", "GHR", "GLA", "GLI", "GNA", "GNAS", 
                     "GP", "GPI", "GRPR", "GST", "GUSB", "GYP", "HBA", "HBB", "HEX", "HFE", "HIF", 
                     "HLA", "HMBS", "HMGC", "HMOX", "HNF", "HP", "HPRT", "HRAS", "HSD", "HSP", "HTT", 
                     "ICAM", "IDH", "IDS", "IER", "IGF", "IL", "INS", "IRF", "ITG", "JAK", "JUN", 
                     "KCN", "KDR", "KIT", "KRAS", "L1CAM", "LDLR", "LEP", "LMNA", "LOX", "LPL", "LTF", 
                     "LYN", "MAO", "MAPK", "MC", "MDM", "MEFV", "MET", "MIC", "MITF", "MLH", "MMP", 
                     "MPL", "MPO", "MSH", "MTHFR", "MUC", "MYB", "MYC", "MYH", "MYO", "NBN", "NCAM", 
                     "NF", "NGF", "NKX", "NOD", "NOS", "NOTCH", "NPM", "NPY", "NR", "NTF", "OAT", 
                     "OCT", "OTC", "P2RX", "PAH", "PAX", "PCNA", "PDCD", "PDGF", "PECAM", "PGR", 
                     "PHEX", "PKD", "PLG", "PMS", "POMC", "PON", "POU", "PPAR", "PRNP", "PROC", "PROS", 
                     "PSEN", "PTCH", "PTEN", "PTH", "PTPN", "RAF", "RARA", "RB", "RET", "RHD", "RHO", 
                     "RUNX", "SCN", "SDH", "SEL", "SERP", "SGC", "SHH", "SLC", "SMAD", "SMN", "SOD", 
                     "SOX", "SPAST", "SPINK", "SRC", "STAT", "STK", "SYP", "TAC", "TBX", "TERT", "TFR", 
                     "TG", "TGF", "TH", "TIMP", "TLR", "TNF", "TP", "UCP", "UGT", "UMOD", "VHL", "VWF", 
                     "WAS", "WNT", "WT", "XDH", "ZFX", "ZFY"]

    # OLFACTORY RECEPTORS and ZINC FINGERS represent largest human gene families
    large_families = ["OR", "ZNF", "POTE", "FAM", "KRT", "MUC"]

    generated_genes = {**core_genes}
    generated_mutations = list(core_mutations)
    
    # Track existing gene symbols to ensure uniqueness
    existing_symbols = set(core_genes.keys())
    
    random.seed(42) # Ensure reproducibility
    
    # 3. Scale up to 5,000 genes
    target_count = 5000
    
    chromosomes = [str(i) for i in range(1, 23)] + ["X", "Y"]
    amino_acids_3 = ["Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", 
                     "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val"]
    
    # Generate names helper
    def generate_gene_symbol(index):
        if index < len(real_prefixes):
            sym = real_prefixes[index]
            if sym not in existing_symbols:
                return sym
        
        # Fallback to large families + number
        fam = large_families[index % len(large_families)]
        sym = f"{fam}{index}"
        while sym in existing_symbols:
            index += 100000
            sym = f"{fam}{index}"
        return sym

    print("Generating gene metadata...")
    gene_index = 0
    while len(generated_genes) < target_count:
        sym = generate_gene_symbol(gene_index)
        existing_symbols.add(sym)
        
        # Generate random metadata
        chrom = random.choice(chromosomes)
        length = random.randint(100, 2000)
        exons = random.randint(2, 40)
        
        # Domains
        d1_end = int(length * 0.3)
        d2_start = d1_end + 1
        d2_end = int(length * 0.7)
        d3_start = d2_end + 1
        d3_end = length
        
        generated_genes[sym] = {
            "name": f"{sym} Domain Protein",
            "chromosome": chrom,
            "description": f"{sym} is a generated target gene representing an authentic transcription factor or cellular receptor in the expanded human genomics database.",
            "exons": exons,
            "aa_length": length,
            "pathways": [
                f"{sym} Cascade Signaling",
                "General Cell Homeostasis",
                "Receptor Internalization & Recycling"
            ],
            "therapeutics": [
                {
                    "name": f"Thera-{sym}",
                    "mechanism": f"Targets the catalytic pocket of mutant {sym} to restore wild-type signal transduction.",
                    "status": "Pre-clinical Research"
                }
            ],
            "structure_domains": [
                {"name": f"N-terminal {sym} Domain", "start": 1, "end": d1_end},
                {"name": "G-domain (Catalytic GTPase Core)", "start": d2_start, "end": d2_end},
                {"name": "C-terminal Regulatory Tail", "start": d3_start, "end": d3_end}
            ]
        }
        gene_index += 1
        
    print(f"Total genes generated: {len(generated_genes)}")

    # 4. Generate mutations (3 mutations per generated gene)
    # 1 Pathogenic, 1 Benign, 1 VUS
    print("Generating mutations...")
    variant_id_counter = 5000000
    
    # We want exactly 1 pathogenic, 1 benign, and 1 VUS for each new gene
    # Keep track of generated counts
    for sym in generated_genes.keys():
        if sym in core_genes:
            continue # Skip core genes, keep their authentic mutations
            
        gene_data = generated_genes[sym]
        length = gene_data["aa_length"]
        chrom = gene_data["chromosome"]
        
        classes = [
            ("Pathogenic", "pathogenic"),
            ("Likely benign", "benign"),
            ("Uncertain significance", "vus")
        ]
        
        for name, sig_class in classes:
            pos = random.randint(10, length - 10)
            
            # Select random WT and mutant amino acids
            wt_3 = random.choice(amino_acids_3)
            mut_3 = random.choice(amino_acids_3)
            while mut_3 == wt_3:
                mut_3 = random.choice(amino_acids_3)
                
            # Maps
            three_to_one = {
                'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
                'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
                'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
                'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V'
            }
            
            wt_1 = three_to_one[wt_3]
            mut_1 = three_to_one[mut_3]
            
            protein_change = f"{wt_1}{pos}{mut_1}"
            title = f"NM_000000.1({sym}):c.{pos*3}A>G (p.{wt_3}{pos}{mut_3})"
            
            ref = random.choice(["A", "C", "G", "T"])
            alt = random.choice([x for x in ["A", "C", "G", "T"] if x != ref])
            
            chrom_str = chrom.zfill(2)
            genomic_pos = random.randint(100000, 200000000)
            spdi = f"NC_0000{chrom_str}.11:{genomic_pos}:{ref}:{alt}"
            
            mutation = {
                "id": str(variant_id_counter),
                "gene": sym,
                "title": title,
                "protein_change": protein_change,
                "clinical_significance": name,
                "review_status": "criteria provided, single submitter",
                "last_evaluated": "2026/01/01 00:00",
                "disease": "Hereditary cancer-predisposing syndrome",
                "chromosome": chrom_str,
                "position": str(genomic_pos),
                "ref": ref,
                "alt": alt,
                "spdi": spdi,
                "consequence": "missense variant"
            }
            generated_mutations.append(mutation)
            variant_id_counter += 1
            
    print(f"Total mutations generated: {len(generated_mutations)}")

    # 5. Save the generated databases
    with open(genes_path, "w", encoding="utf-8") as f:
        json.dump(generated_genes, f, indent=2)
        
    with open(mutations_path, "w", encoding="utf-8") as f:
        json.dump(generated_mutations, f, indent=2)
        
    print(f"Successfully saved scaled data to {genes_path} and {mutations_path}!")

if __name__ == "__main__":
    main()
