import re

def clean_pathway(value: str) -> str:
    label = value.replace("HALLMARK_", "").replace("_", " ").lower()
    label = label[:1].upper() + label[1:]
    replacements = {"tnfa": "TNFa", "nfkb": "NF-kB", "il2": "IL2", "stat5": "STAT5", "p53": "p53", "uv": "UV", "pi3k": "PI3K", "akt": "AKT", "mtorc1": "mTORC1", "tfg": "TGF"}
    for old, new in replacements.items():
        label = re.sub(rf"\b{re.escape(old)}\b", new, label, flags=re.IGNORECASE)
    return label
