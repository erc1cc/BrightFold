"""BrightFold: predict how one amino-acid change affects GFP brightness."""
# streamlit run app.py
from pathlib import Path

import joblib
import pandas as pd
import streamlit as st

from src.features import build_features

amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
typical_bright = 3.65   # median dms score of the training variants
dim_cutoff = 2.5    # dms score below this counts as dim


@st.cache_resource
def load_bundle():
    # load once and reuse instead of reloading on every click
    return joblib.load(Path(__file__).parent/'models'/'brightfold.joblib')

bundle = load_bundle()
target_seq = bundle['target_seq']

st.title('Brightfold')
st.write('Predicts the fluorescence of green fluorescent protein (GFP) after a single amino acid change')

position = st.number_input('Position (3 - 237)', min_value=3, max_value=237, value=65, step=1)
original = target_seq[position-1]
st.write(f'The amino acid at position {position} is **{original}**.')

new = st.selectbox('Change it to', [aa for aa in amino_acids if aa != original])

mutant = f'{original}{position}{new}'
row = pd.DataFrame({'mutant': [mutant], 'position': [position]})
X = build_features(row, target_seq, include_properties=True)
prediction = bundle['model'].predict(X[bundle['cols']])[0]

st.metric(f'Predicted fluorescence for {mutant}', f'{prediction:.2f}')
st.caption(f'A typical bright variant scores about {typical_bright}. Below {dim_cutoff} counts as dim.')

with st.expander("What this model can and can't do"):
    st.markdown("""
- The model was trained on one protein with single changes only.
- The test results showed that the average error on 214 unseen variants was 0.32, vs 0.34 for always guessing the typical value. 
It's slightly better, but still not very clear
- However, it's better at flagging changes that results in a variant that is likely dim (AUC 0.77). 
Its predictions stay close to typical brightness, so a low number is 'likely harmful', not an exact value.
- It doesn't use 3D structures
""")