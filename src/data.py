import pandas as pd
import numpy as np
from pathlib import Path

brightfold_root = Path(__file__).resolve().parent.parent
data_path = brightfold_root/'data'
assay = 'GFP_AEQVI_Sarkisyan_2016'
expected_count = 1084
seq_len = 238

def load_single_mutants():
    ref = pd.read_csv(data_path/'DMS_substitutions.csv')
    target_seq = ref.loc[ref["DMS_id"] == assay, "target_seq"].iloc[0]      #print(ref.columns, target_seq)

    DMS = pd.read_csv(data_path/f'{assay}.csv')     # load mutation data
    gfp = pd.DataFrame(DMS)     #print(gfp)


    single_pair_mutations = [i for i in gfp.get('mutant').values if ':' not in i]
    # filtered dataframe

    def get_position(mutant: str)->int:
        return int(mutant[1:-1])    # keeps everything at 1 based indexing

    _singles = gfp[gfp['mutant'].isin(single_pair_mutations)]  
    singles = _singles.assign(position=_singles.get('mutant').apply(get_position)).reset_index(drop=True)

    validate(singles, target_seq)
    
    return singles, target_seq


def validate(singles, target):
    # checks for target sequences 238 long, 1084 rows in singles, no missing scores, no duplicates, positions are all 1-238
    if len(target) != seq_len:
        raise ValueError(f'Length of target sequence:({target}) does not match expected:{seq_len}.')
    print(f'Length of target sequence: ({len(target)}) matches expected: {seq_len}.')

    if len(singles.values) != expected_count:
        raise ValueError(f'Length of input {len(singles.values)} does not match expected {expected_count}.')
    print(f'Length of input {len(singles.values)} matches expected {expected_count}.')

    if singles['DMS_score'].isna().sum() != 0:
        raise ValueError(f'There are {singles["DMS_score"].isna().sum()} missing scores.')
    print(f'There are {singles["DMS_score"].isna().sum()} missing scores.')

    if singles['mutant'].duplicated().sum() != 0:
        raise ValueError(f'There are {singles["mutant"].duplicated().sum()} duplicated values.')
    print(f'There are {singles["mutant"].duplicated().sum()} duplicated values.')

    if not singles['position'].between(1, seq_len).all():
        raise ValueError('Not all position values are between 1 and 238.')
    print('All position values are between 1 and 238.')

    
    # checks if mutations are correct
    checkarray = np.array([])
    for mutation, mutated_sequence in zip(singles.get('mutant'), singles.get('mutated_sequence')):
        # split mutation
        original = mutation[0]
        position = int(mutation[1:-1]) - 1    # to account for python's 0-based indexing
        new = mutation[-1]
        #print(original, position, new)
        
        if new != mutated_sequence[position]:   # check if new amino acid matches
            checkarray = np.append(checkarray, 1)
            continue
        elif original != target[position]: # check if the recorrected mutated sequence matches the target seq
            checkarray = np.append(checkarray, 1)
            continue
        checkarray = np.append(checkarray, 0)
    
    if sum(checkarray) != 0:
        raise ValueError(f'{sum(checkarray)} mutations do not match the target sequence.')
    print('All mutations match the target sequence.')

    print('Mutated sequence and stated mutation match the target sequence.')
    return True


if __name__ == '__main__':
    print(load_single_mutants())