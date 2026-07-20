import urllib.request
import urllib.parse
import json
import xml.etree.ElementTree as ET
import ssl
import time
import os

# Bypass SSL certificate checks if needed in developer environment
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def fetch_json(endpoint, params):
    url = BASE_URL + endpoint + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, context=ctx) as response:
                return json.loads(response.read().decode('utf-8'))
        except Exception as e:
            print(f"Error fetching {url}: {e}. Retrying in 2 seconds...")
            time.sleep(2)
    return {}

def search_variants(gene, clinsig, max_ids=15):
    query = f"{gene}[gene] AND \"missense variant\"[molecular_consequence] AND \"{clinsig}\"[clinsig]"
    params = {
        'db': 'clinvar',
        'term': query,
        'retmode': 'json',
        'retmax': max_ids
    }
    res = fetch_json("esearch.fcgi", params)
    return res.get('esearchresult', {}).get('idlist', [])

def get_variant_summaries(ids):
    if not ids:
        return {}
    params = {
        'db': 'clinvar',
        'id': ",".join(ids),
        'retmode': 'json'
    }
    res = fetch_json("esummary.fcgi", params)
    return res.get('result', {})

def parse_summary(uid, data):
    # Extract gene
    genes = data.get('genes', [])
    gene_symbol = genes[0].get('symbol', 'Unknown') if genes else 'Unknown'
    
    # Extract titles and change info
    title = data.get('title', '')
    
    # Try to extract protein change from title or protein_change field
    protein_change = data.get('protein_change', '')
    if not protein_change:
        # Example: NM_000546.6(TP53):c.818G>A (p.Arg273His) -> p.Arg273His
        if "(p." in title:
            start_idx = title.find("(p.") + 3
            end_idx = title.find(")", start_idx)
            if start_idx != -1 and end_idx != -1:
                protein_change = title[start_idx:end_idx]
    
    # Extract clinical significance
    clinsig = data.get('germline_classification', {}).get('description', 'Uncertain significance')
    review_status = data.get('germline_classification', {}).get('review_status', '')
    last_evaluated = data.get('germline_classification', {}).get('last_evaluated', '')
    
    # Extract traits/phenotypes
    traits = []
    for trait in data.get('germline_classification', {}).get('trait_set', []):
        traits.append(trait.get('trait_name', ''))
    traits = [t for t in traits if t]
    disease = traits[0] if traits else "General disease susceptibility"
    
    # Extract genomic coordinates (GRCh38)
    chrom = data.get('chr_sort', '')
    start_pos = ""
    ref_allele = ""
    alt_allele = ""
    spdi = ""
    
    variation_sets = data.get('variation_set', [])
    if variation_sets:
        var_set = variation_sets[0]
        spdi = var_set.get('canonical_spdi', '')
        # Parse SPDI if present: NC_000017.11:7670607:C:G
        if spdi and spdi.count(':') == 3:
            parts = spdi.split(':')
            # spdi pos is 0-indexed, let's adjust or keep it
            # Let's extract alleles
            ref_allele = parts[2]
            alt_allele = parts[3]
        
        # Look for GRCh38 location
        for loc in var_set.get('variation_loc', []):
            if loc.get('assembly_name') == 'GRCh38':
                start_pos = loc.get('start', '')
                break
                
    # Consequence
    consequence = "missense variant"
    consequences = data.get('molecular_consequence_list', [])
    if consequences:
        consequence = consequences[0]
        
    return {
        "id": uid,
        "gene": gene_symbol,
        "title": title,
        "protein_change": protein_change,
        "clinical_significance": clinsig,
        "review_status": review_status,
        "last_evaluated": last_evaluated,
        "disease": disease,
        "chromosome": chrom,
        "position": start_pos,
        "ref": ref_allele,
        "alt": alt_allele,
        "spdi": spdi,
        "consequence": consequence
    }

def main():
    genes = ["TP53", "BRCA1", "CFTR", "EGFR", "KRAS"]
    clinsigs = ["pathogenic", "benign", "uncertain significance"]
    
    all_compiled = []
    
    print("Starting data collection from ClinVar...")
    for gene in genes:
        print(f"\nProcessing gene: {gene}")
        for sig in clinsigs:
            print(f"  Searching for {sig} variants...")
            ids = search_variants(gene, sig, max_ids=12)
            print(f"    Found {len(ids)} variant IDs.")
            
            if ids:
                summaries = get_variant_summaries(ids)
                count = 0
                for uid in ids:
                    if uid in summaries:
                        parsed = parse_summary(uid, summaries[uid])
                        # Only include if we successfully extracted a protein change
                        # which is crucial for our amino acid predictor
                        if parsed.get('protein_change'):
                            all_compiled.append(parsed)
                            count += 1
                print(f"    Compiled {count} valid missense mutations.")
                time.sleep(1) # Be a good API citizen
                
    # Write to data directory
    os.makedirs("C:/Users/91799/.gemini/antigravity/scratch/mutation-impact-predictor/data", exist_ok=True)
    out_path = "C:/Users/91799/.gemini/antigravity/scratch/mutation-impact-predictor/data/mutations.json"
    
    with open(out_path, "w") as f:
        json.dump(all_compiled, f, indent=2)
        
    print(f"\nSuccess! Saved {len(all_compiled)} variants to {out_path}")

if __name__ == "__main__":
    main()
