import numpy as np
full_thermo_data = pd.read_csv("ThermoDF2_FULL.csv")

ThermoDF = pd.DataFrame(full_thermo_data)# columns=['Pair One', 'Pair Two', 'Delta H', 'dH_unc', 'Delta S', 'dS_unc'])
# Calculate Gibbs at standard temp (37C / 310.15K) for the lookup table
ThermoDF['Gibbs free energy'] = ThermoDF['Delta H'] - (310.15 * ThermoDF['Delta S'] / 1000.0)

TerminalAndCorrection = {
    'terminal_AT_enthalpy':         4.85495,
    'terminal_AT_entropy':          15.0479,
    'terminal_CG_enthalpy':         2.76222,
    'terminal_CG_entropy':          8.57724,
    'symmetry_correction_entropy':  -0.587328,
}

# 2. Operating Concentrations (Target-limited RPA)
class Concentrations:
    DivalentSaltConc = 14.0   # mM (Common RPA MgAc conc)
    dNTPConc = 1.8            # mM (Common RPA dNTP conc)
    MonovalentSaltConc = 100  # mM (Common RPA KAc conc)
    OligoConc = 0.5           # uM (Primer)
    TemplateConc = 1e-6       # uM (1 pM Template)

# 3. Core Thermodynamic Function
def calculate_thermodynamics(PlusSense, MinusSense, TmVar):
    """Calculates thermodynamic parameters for a given duplex."""
    OutputDict = {'Enthalpy': 0.2, 'Entropy': -5.7} # Initiation values (kcal/mol and eu)
    
    # Pair up the sequences (5' to 3' and 3' to 5' aligned)
    NN_pairs = list(zip([PlusSense[i:i+2] for i in range(len(PlusSense)-1)],
                        [MinusSense[i:i+2] for i in range(len(MinusSense)-1)]))
    
    # Sum NN Contributions
    for p1, p2 in NN_pairs:
        match = ThermoDF[(ThermoDF['Pair One'] == p1) & (ThermoDF['Pair Two'] == p2)]
        if match.empty: # Check reverse direction
            match = ThermoDF[(ThermoDF['Pair One'] == p2[::-1]) & (ThermoDF['Pair Two'] == p1[::-1])]
            
        if not match.empty:
            OutputDict['Enthalpy'] += match.iloc[0]['Delta H']
            OutputDict['Entropy'] += match.iloc[0]['Delta S']
        else:
            return None # Fail cleanly if pair not found

    # Terminal Penalties
    for terminal in [PlusSense[0] + MinusSense[0], PlusSense[-1] + MinusSense[-1]]:
        if terminal in ['AT', 'TA']:
            OutputDict['Enthalpy'] += TerminalAndCorrection['terminal_AT_enthalpy']
            OutputDict['Entropy'] += TerminalAndCorrection['terminal_AT_entropy']
        elif terminal in ['CG', 'GC']:
            OutputDict['Enthalpy'] += TerminalAndCorrection['terminal_CG_enthalpy']
            OutputDict['Entropy'] += TerminalAndCorrection['terminal_CG_entropy']

    # Symmetry Correction
    if PlusSense == "".join([{'A':'T','T':'A','C':'G','G':'C'}[b] for b in PlusSense[::-1]]):
        OutputDict['Entropy'] += TerminalAndCorrection['symmetry_correction_entropy']

    # Salt Correction
    if TmVar.DivalentSaltConc > TmVar.dNTPConc:
        SaltConc = (TmVar.MonovalentSaltConc + (120 * ((TmVar.DivalentSaltConc - TmVar.dNTPConc)**0.5))) * 10**-3
    else:
        SaltConc = TmVar.MonovalentSaltConc * 10**-3

    PhosphatesPresent = (len(PlusSense) * 2) - 2
    OutputDict['Adjusted Entropy'] = OutputDict['Entropy'] + (0.368 * (PhosphatesPresent / 2) * np.log(SaltConc))
    
    return OutputDict

# 4. Theta Calculation Functions
def calculate_equilibrium_constant(dH_cal, dS_cal, T_celsius):
    R = 1.9872 # cal / (mol · K)
    T_kelvin = T_celsius + 273.15
    dG = dH_cal - (T_kelvin * dS_cal)
    return np.exp(-dG / (R * T_kelvin))

def solve_fraction_bound(K, C_A, C_B):
    if K < 1e-10: return 0.0 # Heuristic override for extremely unstable primer-template pairs
    
    a = K
    b = -(K * C_A + K * C_B + 1)
    c = K * C_A * C_B
    
    # Using max(0, ...) prevents math domain errors from floating point precision limits
    x = (-b - np.sqrt(max(0, b**2 - 4*a*c))) / (2*a)
    return x / C_A

# Utility to get perfect match (MinusSense is 3' to 5' read left-to-right to align with PlusSense)
def get_complement(seq):
    return "".join([{'A':'T','T':'A','C':'G','G':'C'}[b] for b in seq])

# Molar conversions for the solver
C_A_molar = Concentrations.TemplateConc * 1e-6
C_B_molar = Concentrations.OligoConc * 1e-6
results = []

for _, row in blast_hits.iterrows():
    plus_seq = str(row["query_sequence"])
    minus_seq = str(row["subject_sequence"])
      
    # Run Thermodynamics
    thermo = calculate_thermodynamics(plus_seq, minus_seq, Concentrations)
            
    if thermo:
    # Convert dH from kcal/mol to cal/mol for K calculation
        dH_cal = thermo['Enthalpy'] * 1000 
        dS_cal = thermo['Adjusted Entropy']
                
        # Calculate Theta at 37C 
        K_37 = calculate_equilibrium_constant(dH_cal, dS_cal, 37)
        theta_37 = solve_fraction_bound(K_37, C_A_molar, C_B_molar)

        L = len(plus_seq)
        gc_count = minus_seq.count('G') + minus_seq.count('C')
        gc_content = gc_count/ L * 100
                
        results.append({
            'Length': L,
            'Primer': plus_seq,
            'Template':minus_seq,
            'GC_Content': gc_content,
            'Theta_37C': theta_37
        })

    thermals = pd.DataFrame(results)

thermals