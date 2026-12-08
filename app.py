from dataclasses import replace
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from models import Parameters, evolve, stellar_mdf

st.set_page_config(page_title='ChemWorks', page_icon='🌌', layout='wide')
st.title('ChemWorks')
st.subheader('Galactic Chemical Evolution')
st.write('Explore how star formation, gas loss, gas accretion, and initial enrichment shape a galaxy’s chemical history.')
with st.sidebar:
    st.header('Shared physics')
    solar = st.number_input('Solar metal mass fraction Z☉', 0.005, 0.03, 0.014, 0.001, format='%.3f')
    y = st.slider('True yield p / Z☉', 0.1, 3.0, 1.0, 0.1,
                  help='New metal mass returned per mass locked in long-lived stars and remnants.')
    r = st.slider('Returned fraction R', 0.0, 0.8, 0.4, 0.05)
    efficiency = st.slider('Star formation efficiency ε (Gyr⁻¹)', 0.05, 1.0, 0.3, 0.05)
    duration = st.slider('Evolution time (Gyr)', 0.5, 14.0, 13.0, 0.5)
    st.header('Model differences')
    eta = st.slider('Leaky box: outflow / SFR (η)', 0.0, 5.0, 1.0, 0.1)
    lam = st.slider('Accreting box: inflow / SFR (Λ)', 0.0, 2.0, 0.6, 0.05)
    zin = st.slider('Accreting box: inflow Z / Z☉', 0.0, 0.5, 0.0, 0.05)
    z0 = st.slider('Pre-enriched box: initial Z / Z☉', 0.01, 1.0, 0.1, 0.01)
    st.caption('All models begin with one unit of gas and no stars. Pre-enriched means a closed box with initial metals.')

base = Parameters(yield_z=y*solar, return_fraction=r, efficiency=efficiency, duration=duration)
params = {'Closed box': base, 'Leaky box': replace(base, outflow_loading=eta),
          'Accreting box': replace(base, inflow_loading=lam, inflow_z=zin*solar),
          'Pre-enriched box': replace(base, initial_z=z0*solar)}
selected = st.multiselect('Compare models', list(params), default=list(params))
histories = {name: evolve(params[name]) for name in selected}
colors = dict(zip(params, ['#2563eb', '#e67e22', '#16a085', '#9b59b6']))
tabs = st.tabs(['Chemical history', 'Stellar metallicity distribution', 'Gas and stars', 'Equations & activities'])

def chart(x, ykey, xlabel, ylabel, scale=1):
    fig = go.Figure()
    for name, h in histories.items():
        fig.add_scatter(x=h[x], y=h[ykey]/scale, name=name, mode='lines',
                        line=dict(color=colors[name], width=3))
    fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel, height=430,
                      margin=dict(t=20), legend=dict(orientation='h', y=1.14))
    return fig

with tabs[0]:
    a, b = st.columns(2)
    a.plotly_chart(chart('time', 'metallicity', 'Time (Gyr)', 'Gas Z / Z☉', solar), width='stretch')
    b.plotly_chart(chart('gas_fraction', 'metallicity', 'Gas fraction μ = Mg / (Mg + M★)', 'Gas Z / Z☉', solar), width='stretch')
    st.caption('Stars inherit the gas metallicity at birth. Curves cover the same elapsed time; their final gas fractions differ.')
with tabs[1]:
    bins = st.slider('Number of metallicity bins', 20, 120, 60, 10)
    upper = max([1.0] + [float(np.log10(max(h['metallicity'].max()/solar, 1e-8)))+0.1 for h in histories.values()])
    edges = np.linspace(-5, upper, bins+1)
    fig = go.Figure()
    for name, h in histories.items():
        density = stellar_mdf(h, edges, solar)
        fig.add_scatter(x=(edges[1:]+edges[:-1])/2, y=density, name=name,
                        mode='lines', line=dict(color=colors[name], shape='hvh'))
    fig.update_layout(xaxis_title='[M/H] ≈ log₁₀(Z/Z☉)', yaxis_title='Fraction of locked stellar mass per dex', height=450)
    st.plotly_chart(fig, width='stretch')
    st.caption('Each model is normalized by its total locked stellar mass. The plotted range starts at −5 dex; any lower-metallicity mass is omitted without renormalizing. This is a total-metallicity proxy, not an iron abundance prediction. No measurement scatter is applied.')
    st.info('G-dwarf problem: the simple closed box predicts many metal-poor long-lived stars. Explore whether inflow or initial enrichment reduces that fraction.')
with tabs[2]:
    a, b = st.columns(2)
    a.plotly_chart(chart('time', 'gas', 'Time (Gyr)', 'Gas mass / initial gas mass'), width='stretch')
    b.plotly_chart(chart('time', 'stars', 'Time (Gyr)', 'Locked stellar mass / initial gas mass'), width='stretch')
    st.plotly_chart(chart('time', 'sfr', 'Time (Gyr)', 'SFR / initial gas mass (Gyr⁻¹)'), width='stretch')
with tabs[3]:
    st.markdown('''### A single, well-mixed gas reservoir
These models assume instantaneous recycling, instantaneous mixing, a constant yield and returned fraction, and outflow with the same composition as the gas. Delayed Type Ia supernovae, individual elements, and spatial structure are omitted.
The stellar mass includes long-lived stars and remnants. All masses are in units of the initial gas mass.''')
    st.latex(r'\psi=\epsilon M_g,\quad A=\Lambda\psi,\quad W=\eta\psi')
    st.latex(r'\frac{dM_g}{dt}=-(1-R+\eta-\Lambda)\psi,\qquad \frac{dM_\star}{dt}=(1-R)\psi')
    st.latex(r'\frac{d(M_g Z)}{dt}=p(1-R)\psi-Z(1-R+\eta)\psi+Z_A\Lambda\psi')
    st.latex(r'\frac{dZ}{dt}=\epsilon\left[p(1-R)+\Lambda(Z_A-Z)\right]')
    st.markdown('Here **p** is the true yield per mass locked, **R** the returned fraction, **Λ** inflow/SFR, and **η** outflow/SFR. Solutions are evaluated analytically, including the constant-gas-mass limit.')
    st.latex(r'Z_{\rm closed}=Z_0+p\ln(1/\mu),\qquad \mu=\frac{M_g}{M_g+M_\star}')
    st.latex(r'Z_{\rm eq}=Z_A+\frac{p(1-R)}{\Lambda}\quad(\Lambda>0)')
    st.markdown('''At fixed time, a well-mixed outflow does not change Z in this linear star formation model; it lowers the remaining gas mass. At fixed gas fraction, the leaky box has lower Z. The effective yield against ln(initial gas mass / gas mass) is p(1−R)/(1−R+η).

For the accreting box, Λ = 1−R gives constant gas mass; larger Λ makes the gas reservoir grow. This is an SFR-proportional accretion model.

### Try in class
1. Set η and Λ to zero. Which curves coincide?
2. Double the yield. What changes in Z and in the stellar distribution?
3. Increase η. Compare enrichment at fixed time and at fixed gas fraction.
4. Set Λ = 1−R. Explain the gas mass and equilibrium metallicity.
5. Increase initial enrichment. Where do the lowest-metallicity stars go?

Background: [MIT stellar and chemical evolution lecture](https://ocw.mit.edu/courses/8-902-astrophysics-ii-fall-2023/) and [Spitoni (2015), analytical chemical evolution models](https://doi.org/10.1093/mnras/stv1003).''')

if histories:
    st.subheader('Final model values')
    st.dataframe(pd.DataFrame([{'Model': name, 'Gas fraction': h['gas_fraction'][-1],
        'Gas Z / Z☉': h['metallicity'][-1]/solar, 'Locked stellar mass': h['stars'][-1],
        'Accreted mass': h['accreted'][-1], 'Expelled mass': h['expelled'][-1]} for name,h in histories.items()]), hide_index=True)
    rows = []
    for name,h in histories.items():
        df = pd.DataFrame(h).rename(columns={'time':'time_gyr', 'metallicity':'Z'})
        df.insert(0, 'model', name)
        for key,value in vars(params[name]).items():
            df['parameter_'+key] = value
        df['solar_Z'] = solar
        rows.append(df)
    st.download_button('Download model histories (CSV)', pd.concat(rows).to_csv(index=False), 'chemical_evolution.csv', 'text/csv')
