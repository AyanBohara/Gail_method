from flask import Flask, request, render_template, jsonify
import pyreadr
import os

app = Flask(__name__)

# Load and print contents of each .rda file for inspection
DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
datasets = {}
if os.path.exists(DATA_DIR):
    for fname in os.listdir(DATA_DIR):
        if fname.endswith('.rda'):
            result = pyreadr.read_r(os.path.join(DATA_DIR, fname))
            print(f"Contents of {fname}:")
            for key in result.keys():
                print(f"  Variable: {key}")
                print(result[key])
            datasets[fname] = result

# Dummy Gail risk calculation (replace with real logic using datasets)
def gail_risk(inputs, datasets):
    import numpy as np
    # Map form inputs to available Gail model variables
    try:
        age = int(inputs.get('age', 35))
    except:
        age = 35
    race_map = {
        'white': 'Wh.Gail',
        'black': 'AA.CARE',
        'hispanic': 'HU.Gail',
        'asian': 'Asian.AABCS',
        'other': 'Wh.Gail',
    }
    race = race_map.get(inputs.get('race', 'white'), 'Wh.Gail')
    # Biopsy
    biop_val = inputs.get('biopsy_benign_num')
    try:
        n_biop = int(biop_val) if biop_val not in (None, '', 'None') else 0
    except (ValueError, TypeError):
        n_biop = 0

    # Atypical hyperplasia
    atypical = inputs.get('biopsy_atypical', 'no')
    has_atypical = 1 if atypical == 'yes' else 0
    # Age at menarche (use lowest value in range)
    menarche = inputs.get('menarche_age', '12-13')
    if menarche in ['7-11', '7 to 11']:
        age_men = 11
    elif menarche in ['12-13', '12 to 13']:
        age_men = 12
    elif menarche in ['14+', '14 or older']:
        age_men = 14
    else:
        age_men = 12
    # Age at first birth (use lowest value in range, or 0 for none)
    first_birth = inputs.get('first_birth_age', 'none')
    if first_birth in ['none', 'No Births']:
        age_first = 0
    elif first_birth in ['<20', 'Under 20']:
        age_first = 20
    elif first_birth in ['20-24', '20 to 24']:
        age_first = 20
    elif first_birth in ['25-29', '25 to 29']:
        age_first = 25
    elif first_birth in ['30+', '30 or older']:
        age_first = 30
    else:
        age_first = 20
    # Relatives
    rels = inputs.get('relatives_bc', '0')
    if rels in ['0', 'None']:
        n_rels = 0
    elif rels in ['1']:
        n_rels = 1
    elif rels in ['2+', '2 or more']:
        n_rels = 2
    else:
        n_rels = 0
    # Get coefficients for race
    import collections
    # --- Extract DataFrames ---
    beta = None
    for k in datasets.keys():
        if 'BrCa_beta' in k:
            beta = datasets[k]
            if isinstance(beta, (dict, collections.OrderedDict)):
                beta = list(beta.values())[0]
            break
    lambda1 = None
    for k in datasets.keys():
        if 'BrCa_lambda1' in k:
            lambda1 = datasets[k]
            if isinstance(lambda1, (dict, collections.OrderedDict)):
                lambda1 = list(lambda1.values())[0]
            break
    lambda2 = None
    for k in datasets.keys():
        if 'BrCa_lambda2' in k:
            lambda2 = datasets[k]
            if isinstance(lambda2, (dict, collections.OrderedDict)):
                lambda2 = list(lambda2.values())[0]
            break
    if beta is None or lambda1 is None or lambda2 is None:
        return {'five_year_risk': 0, 'five_year_avg_risk': 0, 'lifetime_risk': 0, 'lifetime_avg_risk': 0}
    # --- Calculate Relative Risk (Gail model logic, available variables only) ---
    rr = np.exp(
        beta.loc['N_Biop', race] * n_biop +
        beta.loc['AgeMen', race] * age_men +
        beta.loc['AgeFst', race] * age_first +
        beta.loc['N_Rels', race] * n_rels
    )
    # Cap relative risk to avoid unrealistic values (higher cap for more variation)
    rr = min(max(rr, 0.1), 10.0)
    # --- Gail Absolute Risk Calculation ---
    def find_age_group(a, age_groups):
        for ag in age_groups:
            parts = ag.replace('[','').replace(')','').split(',')
            try:
                low = int(parts[0])
                high = int(parts[1])
                if a >= low and a < high:
                    return ag
            except:
                continue
        return age_groups[0]
    # 5-year risk
    risk_5yr = 0
    S = 1
    for a in range(age, min(age+5, 90)):
        ag = find_age_group(a, lambda1.index)
        race_col = race if race in lambda1.columns else lambda1.columns[0]
        bc_rate = lambda1.loc[ag, race_col]
        mort_rate = lambda2.loc[ag, race_col]
        risk_year = S * bc_rate * rr
        risk_5yr += risk_year
        S *= (1 - bc_rate * rr - mort_rate)
    risk_5yr = min(risk_5yr * 100, 100)
    avg_5yr = 0
    S_avg = 1
    for a in range(age, min(age+5, 90)):
        ag = find_age_group(a, lambda1.index)
        race_col = race if race in lambda1.columns else lambda1.columns[0]
        bc_rate = lambda1.loc[ag, race_col]
        mort_rate = lambda2.loc[ag, race_col]
        risk_year = S_avg * bc_rate
        avg_5yr += risk_year
        S_avg *= (1 - bc_rate - mort_rate)
    avg_5yr = min(avg_5yr * 100, 100)
    # Lifetime risk (to age 90) with proper competing mortality
    risk_life = 0
    S = 1
    for a in range(age, 90):
        ag = find_age_group(a, lambda1.index)
        race_col = race if race in lambda1.columns else lambda1.columns[0]
        bc_rate = lambda1.loc[ag, race_col]
        mort_rate = lambda2.loc[ag, race_col]
        # Calculate risk for this year
        risk_year = S * bc_rate * rr
        risk_life += risk_year
        # Update survival probability for next year
        S *= (1 - bc_rate * rr - mort_rate)
        # If survival probability drops below a threshold, break early
        if S < 1e-6:
            break
    risk_life = min(risk_life * 100, 100)
    avg_life = 0
    S_avg = 1
    for a in range(age, 90):
        ag = find_age_group(a, lambda1.index)
        race_col = race if race in lambda1.columns else lambda1.columns[0]
        bc_rate = lambda1.loc[ag, race_col]
        mort_rate = lambda2.loc[ag, race_col]
        risk_year = S_avg * bc_rate
        avg_life += risk_year
        S_avg *= (1 - bc_rate - mort_rate)
        if S_avg < 1e-6:
            break
    avg_life = min(avg_life * 100, 100)
    return {
        'five_year_risk': round(risk_5yr, 2),
        'five_year_avg_risk': round(avg_5yr, 2),
        'lifetime_risk': round(risk_life, 2),
        'lifetime_avg_risk': round(avg_life, 2),
    }

@app.route('/', methods=['GET', 'POST'])
def index():
    if request.method == 'POST':
        # Collect all form fields
        inputs = {
            'eligibility_cancer_history': request.form.get('eligibility_cancer_history'),
            'eligibility_brca': request.form.get('eligibility_brca'),
            'age': request.form.get('age'),
            'race': request.form.get('race'),
            'subrace': request.form.get('subrace'),
            'biopsy_benign': request.form.get('biopsy_benign'),
            'biopsy_benign_num': request.form.get('biopsy_benign_num'),
            'biopsy_atypical': request.form.get('biopsy_atypical'),
            'menarche_age': request.form.get('menarche_age'),
            'first_birth_age': request.form.get('first_birth_age'),
            'relatives_bc': request.form.get('relatives_bc'),
        }
        warning = None
        # Eligibility logic for warnings
        if inputs['eligibility_cancer_history'] == 'yes':
            warning = "This tool cannot accurately calculate breast cancer risk for women with a medical history of any breast cancer or DCIS or LCIS. See Other Risk Assessment Tools for more information."
        elif inputs['eligibility_brca'] == 'yes':
            warning = "Other tools may be more appropriate for women with known mutations in either the BRCA1 or BRCA2 gene, or other hereditary syndromes associated with higher risks of breast cancer. See Other Risk Assessment Tools for more information."
        if warning:
            return render_template(
                'form.html',
                five_year_risk=None,
                five_year_avg_risk=None,
                lifetime_risk=None,
                lifetime_avg_risk=None,
                answers=inputs,
                warning=warning
            )
        risks = gail_risk(inputs, datasets)
        return render_template(
            'form.html',
            five_year_risk=risks['five_year_risk'],
            five_year_avg_risk=risks['five_year_avg_risk'],
            lifetime_risk=risks['lifetime_risk'],
            lifetime_avg_risk=risks['lifetime_avg_risk'],
            answers=inputs,
            warning=None
        )
    return render_template('form.html')

# @app.route('/api/gail', methods=['POST'])
# def api_gail():
#     data = request.json
#     risk = gail_risk(data, datasets)
#     return jsonify({'risk': risk})

if __name__ == '__main__':
    app.run(debug=True)
