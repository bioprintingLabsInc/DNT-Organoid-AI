import pandas as pd
import numpy as np

geo_df = pd.read_csv('scratch/gse166297_geo_metadata.csv')
print('GEO metadata samples:', len(geo_df))

# Controls
ctrl_samples = geo_df[geo_df['title'].str.startswith('control')]
print('\nControls batch breakdown:')
print(ctrl_samples[['gsm', 'title', 'batch']])

treatment_groups = [
    ('Acrylamide_IC20_100', 'Acrylamide 6.5 uM (IC20/100)'),
    ('Acrylamide_IC5', 'Acrylamide 450 uM (IC5)'),
    ('Chlorpyrifos_IC20_100', 'Chlorpyrifos 0.3 uM (IC20/100)'),
    ('Chlorpyrifos_IC5', 'Chlorpyrifos 15 uM (IC5)'),
    ('Fluoxetine_IC20_100', 'Fluoxetine 0.12 uM (IC20/100)'),
    ('Fluoxetine_IC5', 'Fluoxetine 10 uM (IC5)'),
    ('MeHg_IC20_100', 'Methylmercury 0.0015 uM (IC20/100)'),
    ('MeHg_IC5', 'Methylmercury 0.1 uM (IC5)'),
    ('Valproic_acid_IC20_100', 'Valproic acid 6 uM (IC20/100)'),
    ('Valproic_acid_IC5', 'Valproic acid 250 uM (IC5)')
]

print('\n=== PER-CONTRAST BATCH DISTRIBUTION AND DESIGN MATRIX RANK ===')
for prefix, label in treatment_groups:
    treat_samples = geo_df[geo_df['title'].str.startswith(prefix)]
    combined = pd.concat([treat_samples, ctrl_samples])
    
    # Cross-tabulation of batch vs condition
    ct = pd.crosstab(combined['batch'], combined['title'].apply(lambda x: 'Control' if x.startswith('control') else 'Treatment'))
    
    # Model matrix for ~ batch + condition
    # Using patsy or statsmodels/pandas get_dummies
    batches = pd.get_dummies(combined['batch'], drop_first=True, dtype=float)
    condition = (combined['title'].apply(lambda x: 0 if x.startswith('control') else 1)).astype(float)
    X = np.column_stack([np.ones(len(combined)), batches.values, condition.values])
    
    rank = np.linalg.matrix_rank(X)
    n_samples = len(combined)
    p_params = X.shape[1]
    df_resid = n_samples - rank
    
    print(f"\n--- {label} ---")
    print(f"Total samples: {n_samples} (8 Treated, 8 Controls)")
    print("Batch distribution (Treated vs Control):")
    for b in ['run_1', 'run_2', 'run_3', 'run_4', 'run_5', 'run_6']:
        t_cnt = ct.loc[b, 'Treatment'] if b in ct.index and 'Treatment' in ct.columns else 0
        c_cnt = ct.loc[b, 'Control'] if b in ct.index and 'Control' in ct.columns else 0
        print(f"  {b}: Treated={t_cnt}, Control={c_cnt}")
    print(f"Model matrix X shape: {X.shape}, Rank: {rank}, Residual df: {df_resid}")
    is_full_rank = (rank == p_params)
    print(f"Full rank: {is_full_rank} (p={p_params}, rank={rank})")
