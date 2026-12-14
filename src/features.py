import pandas as pd

# IMGT Aide-memoire. Hydropathy: Kyte & Doolittle 1982. Volume (Å³): Zamyatnin 1972. Charge at pH 7: H counted as +1, following IMGT.
AA_PROPS = {
    'A': {'hydro': 1.8, 'volume': 88.6, 'charge': 0},
    'R': {'hydro': -4.5, 'volume': 173.4, 'charge': 1},
    'N': {'hydro': -3.5, 'volume': 114.1, 'charge': 0},
    'D': {'hydro': -3.5, 'volume': 111.1, 'charge': -1},
    'C': {'hydro': 2.5, 'volume': 108.5, 'charge': 0},
    'Q': {'hydro': -3.5, 'volume': 143.8, 'charge': 0},
    'E': {'hydro': -3.5, 'volume': 138.4, 'charge': -1},
    'G': {'hydro': -0.4, 'volume': 60.1, 'charge': 0},
    'H': {'hydro': -3.2, 'volume': 153.2, 'charge': 1},
    'I': {'hydro': 4.5, 'volume': 166.7, 'charge': 0},
    'L': {'hydro': 3.8, 'volume': 166.7, 'charge': 0},
    'K': {'hydro': -3.9, 'volume': 168.6, 'charge': 1},
    'M': {'hydro': 1.9, 'volume': 162.9, 'charge': 0},
    'F': {'hydro': 2.8, 'volume': 189.9, 'charge': 0},
    'P': {'hydro': -1.6, 'volume': 112.7, 'charge': 0},
    'S': {'hydro': -0.8, 'volume': 89.0, 'charge': 0},
    'T': {'hydro': -0.7, 'volume': 116.1, 'charge': 0},
    'W': {'hydro': -0.9, 'volume': 227.8, 'charge': 0},
    'Y': {'hydro': -1.3, 'volume': 193.6, 'charge': 0},
    'V': {'hydro': 4.2, 'volume': 140.0, 'charge': 0},
    '-': {'hydro': 0, 'volume': 0, 'charge': 0},
}

def get_letter(seq:str, i:int)->str:
    if i >= len(seq) or i < 0:
        return '-'
    return seq[i]

def build_features(df, target_seq, include_properties=False):
    # builds a table of original, new, and neighboring amino acids
    features = pd.DataFrame(index=df.index)
    idx = df['position'] - 1    # 0 based indexing
    
    features['original'] = [target_seq[i] for i in idx]    # take from target_seq, not the mutant column
    features['new'] = df['mutant'].str[-1]
    for j in (-2, -1, 1, 2):
        features[f'neighbor{j}'] = [get_letter(target_seq, pos + j) for pos in idx]
    features['pos_frac'] = df['position'] / len(target_seq)


    # if include_properties is true, then add 9 more columns using AA_PROPS
    if include_properties:
        props = pd.DataFrame(AA_PROPS).T
        
        for i in props.columns:
            features[f'original_{i}'] = features['original'].map(props[i])
            features[f'new_{i}'] = features['new'].map(props[i])
            features[f'change_{i}'] = features[f'new_{i}']- features[f'original_{i}']

    
    return features


if __name__ == '__main__':
    from src.data import load_single_mutants

    singles, target_seq = load_single_mutants()     # print(target_seq, singles)
    print(build_features(singles, target_seq, include_properties=True))
