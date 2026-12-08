from dataclasses import replace
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from models import Parameters, evolve, stellar_mdf
from observations import load_gcs, parse_uploaded_metallicities, REFERENCE

st.set_page_config(page_title='ChemWorks', page_icon='🌌', layout='wide')
st.title('ChemWorks')
st.subheader('Galactic Chemical Evolution')
st.write('Start with one model, discover how its stellar metallicity distribution forms, then compare different assumptions.')
NAMES = ['Closed box', 'Leaky box', 'Accreting box', 'Pre-enriched box']
COLORS = dict(zip(NAMES, ['#2563eb', '#e67e22', '#16a085', '#9b59b6']))
DESCRIPTIONS = {
    'Closed box': 'A pristine gas reservoir forms stars without gaining or losing gas.',
    'Leaky box': 'Stars form while gas escapes with the same composition as the interstellar gas.',
    'Accreting box': 'Gas enters at a rate proportional to star formation, replenishing and potentially diluting the reservoir.',
    'Pre-enriched box': 'A closed box begins with metals already present in its gas.'}

@st.cache_data(ttl=3600, show_spinner=False)
def observed_catalog():
    try:
        return load_gcs(), None
    except ValueError as error:
        return None, str(error)

with st.sidebar:
    st.header('Shared physics')
    solar = st.number_input('Solar metal mass fraction Z☉', 0.005, 0.03, 0.014, 0.001, format='%.3f')
    y = st.slider('True yield p / Z☉', 0.1, 3.0, 1.0, 0.1,
                  help='New metal mass returned per mass locked in long-lived stars and remnants.')
    r = st.slider('Returned fraction R', 0.0, 0.8, 0.4, 0.05)
    efficiency = st.slider('Star formation efficiency ε (Gyr⁻¹)', 0.05, 1.0, 0.3, 0.05)
    duration = st.slider('Evolution time (Gyr)', 0.5, 14.0, 13.0, 0.5)
    st.header('MDF display')
    bins = st.slider('Number of metallicity bins', 20, 120, 60, 10)
    threshold = st.slider('Metal-poor threshold [M/H]', -2.0, 0.0, -0.5, 0.1)
    show_observed = st.checkbox('Show solar-neighborhood MDF', value=True)
    uploaded = st.file_uploader('Optional observed sample (CSV)', type='csv',
        help='One star per row, with a column named [M/H], mh, [Fe/H], or feh. Overrides the reference sample.')
    st.caption('All models begin with one unit of gas and no stars. Shared physics applies to both model tabs.')

observed, observed_error = None, None
observed_label, abundance = 'GCS IRFM stars within 40 pc (2011)', '[M/H]'
if show_observed:
    if uploaded is not None:
        try:
            observed, abundance = parse_uploaded_metallicities(uploaded)
            observed_label = 'Uploaded observed stars'
        except (ValueError, pd.errors.ParserError, UnicodeError) as error:
            observed_error = str(error)
    else:
        with st.spinner('Loading the solar-neighborhood reference sample…'):
            observed, observed_error = observed_catalog()
    if observed_error:
        st.warning(observed_error + ' Model plots are still available.')
        if uploaded is None and st.button('Retry observed catalog'):
            observed_catalog.clear()
            st.rerun()
    if observed is not None:
        st.caption(f'Observed reference: {observed_label}; N = {len(observed):,}.')
        if abundance == '[Fe/H]':
            st.warning('The uploaded data use [Fe/H]; the model predicts total [M/H]. This overlay is qualitative and assumes these abundance scales are comparable.')

base = Parameters(yield_z=y*solar, return_fraction=r, efficiency=efficiency, duration=duration)


def model_parameters(names, prefix):
    """Only display parameters needed by the models in this view."""
    params = {name: base for name in names}
    if 'Leaky box' in names:
        eta = st.slider('Outflow / SFR (η)', 0.0, 5.0, 1.0, 0.1, key=prefix+'_eta')
        params['Leaky box'] = replace(base, outflow_loading=eta)
    if 'Accreting box' in names:
        a, b = st.columns(2)
        lam = a.slider('Inflow / SFR (Λ)', 0.0, 2.0, 0.6, 0.05, key=prefix+'_lambda')
        zin = b.slider('Inflow Z / Z☉', 0.0, 0.5, 0.0, 0.05, key=prefix+'_zin')
        params['Accreting box'] = replace(base, inflow_loading=lam, inflow_z=zin*solar)
    if 'Pre-enriched box' in names:
        z0 = st.slider('Initial Z / Z☉', 0.01, 1.0, 0.1, 0.01, key=prefix+'_z0')
        params['Pre-enriched box'] = replace(base, initial_z=z0*solar)
    return params


def chart(histories, x, ykey, xlabel, ylabel, scale=1):
    fig = go.Figure()
    for name, h in histories.items():
        fig.add_scatter(x=h[x], y=h[ykey]/scale, name=name, mode='lines',
                        line=dict(color=COLORS[name], width=3))
    fig.update_layout(xaxis_title=xlabel, yaxis_title=ylabel, height=360,
                      margin=dict(t=25), legend=dict(orientation='h', y=1.18))
    return fig


def mdf_chart(histories):
    upper = max([1.0] + [float(np.log10(max(h['metallicity'].max()/solar, 1e-8)))+0.1 for h in histories.values()])
    lower = -5.0
    if observed is not None:
        lower = min(lower, float(np.min(observed))-.05)
        upper = max(upper, float(np.max(observed))+.05)
    edges = np.linspace(lower, upper, bins+1)
    fig = go.Figure()
    if observed is not None:
        counts, _ = np.histogram(observed, edges)
        density = counts/(len(observed)*np.diff(edges))
        fig.add_bar(x=(edges[1:]+edges[:-1])/2, y=density, width=np.diff(edges),
                    name=observed_label, marker_color='#9ca3af', opacity=.45)
    for name, h in histories.items():
        density = stellar_mdf(h, edges, solar)
        # Exact step edges, including the drop to zero at the end.
        fig.add_scatter(x=np.repeat(edges, 2)[1:-1], y=np.repeat(density, 2),
                        name=name, mode='lines', line=dict(color=COLORS[name], width=3))
    fig.add_vline(x=threshold, line_dash='dot', line_color='#6b7280')
    fig.update_layout(xaxis_title='Metallicity (dex): model [M/H] ≈ log₁₀(Z/Z☉)',
        yaxis_title='Normalized distribution per dex', height=560,
        legend=dict(orientation='h', y=1.16), margin=dict(t=60), bargap=0)
    # Start with a useful view of the peak; the full tail remains accessible by zooming out.
    fig.update_xaxes(range=[-2.5, max(0.7, upper)])
    return fig


def below_fraction(h):
    """Fraction of locked mass formed below the threshold, from monotonic Z(t)."""
    zcut = solar*10**threshold
    return float(np.interp(zcut, h['metallicity'], h['stars'], left=0, right=h['stars'][-1])/h['stars'][-1])


def equation_panel(params):
    """Connect the governing equations with the current slider values."""
    with st.container(border=True):
        st.markdown('### Model equations & current parameters')
        equations, values = st.columns([1.3, 1])
        with equations:
            st.latex(r'\psi=\epsilon M_g,\qquad \dot M_\star=(1-R)\psi')
            st.markdown('**ψ (psi) is the star formation rate:** the mass of gas converted into stars per unit time. Here ψ = ε Mg, so a larger gas reservoir or efficiency produces more stars. A fraction R returns immediately to the gas; (1 − R)ψ remains locked in long-lived stars and remnants.')
            st.caption('Physical star formation rates are often quoted in M☉ yr⁻¹. In this app, time is in Gyr and masses are normalized to the initial gas mass, so ψ is expressed in initial gas masses per Gyr.')
            st.latex(r'\dot M_g=-\left(1-R+\eta-\Lambda\right)\psi')
            st.latex(r'\dot Z=\epsilon\left[p(1-R)+\Lambda(Z_A-Z)\right]')
            st.caption('Mg: gas mass · M★: mass locked in stars and remnants · ψ: star formation rate · Z: gas metal mass fraction. A dot means a rate of change with time.')
            if len(params) == 1:
                name, p = next(iter(params.items()))
                if name in ['Closed box', 'Pre-enriched box']:
                    st.latex(r'Z=Z_0+p\ln(1/\mu),\qquad \mu=\frac{M_g}{M_g+M_\star}')
                elif name == 'Leaky box':
                    st.latex(r'Z=\frac{p(1-R)}{1-R+\eta}\ln\!\left(\frac{M_{g,0}}{M_g}\right)')
                elif name == 'Accreting box':
                    if p.inflow_loading > 0:
                        st.latex(r'Z_{\rm eq}=Z_A+\frac{p(1-R)}{\Lambda},\qquad Z(t)=Z_{\rm eq}\left(1-e^{-\epsilon\Lambda t}\right)')
                    else:
                        st.latex(r'\Lambda=0:\qquad Z(t)=p(1-R)\epsilon t')
        with values:
            rows = [
                ('p / Z☉', 'True yield per locked stellar mass', f'{y:.2f}'),
                ('R', 'Returned fraction', f'{r:.2f}'),
                ('ε', 'Star formation efficiency', f'{efficiency:.2f} Gyr⁻¹'),
                ('t', 'Evolution time', f'{duration:.1f} Gyr'),
                ('Z☉', 'Solar metal mass fraction', f'{solar:.3f}'),
            ]
            if len(params) == 1:
                name, p = next(iter(params.items()))
                if name == 'Leaky box':
                    rows.append(('η', 'Outflow / SFR', f'{p.outflow_loading:.2f}'))
                elif name == 'Accreting box':
                    rows.extend([('Λ', 'Inflow / SFR', f'{p.inflow_loading:.2f}'),
                                 ('Z_A / Z☉', 'Inflow metallicity', f'{p.inflow_z/solar:.2f}')])
                elif name == 'Pre-enriched box':
                    rows.append(('Z₀ / Z☉', 'Initial gas metallicity', f'{p.initial_z/solar:.2f}'))
            st.markdown('| Parameter | Meaning | Current value |\n|---|---|---|\n' +
                        '\n'.join(f'| {symbol} | {meaning} | {value} |' for symbol, meaning, value in rows))
            st.caption('Change shared parameters in the sidebar; model-specific controls appear below. Λ and η are measured relative to the total SFR.')
        if len(params) > 1:
            st.markdown('| Model | η: outflow / SFR | Λ: inflow / SFR | Z₀ / Z☉ | Z_A / Z☉ |\n|---|---:|---:|---:|---:|\n' +
                        '\n'.join(f'| {name} | {p.outflow_loading:.2f} | {p.inflow_loading:.2f} | {p.initial_z/solar:.2f} | {p.inflow_z/solar:.2f} |' for name, p in params.items()))
        else:
            p = next(iter(params.values()))
            st.caption(f'Initial Z₀ / Z☉ = {p.initial_z/solar:.2f} · Inflow Λ = {p.inflow_loading:.2f} · Outflow η = {p.outflow_loading:.2f}. Inflow and outflow carry gas at metallicities Z_A and Z, respectively.')


def display_results(params, prefix):
    histories = {name: evolve(p, n=20001) for name, p in params.items()}
    if not histories:
        st.info('Select at least one model to compare.')
        return
    st.subheader('Stellar metallicity distribution')
    with st.container(horizontal=True, horizontal_alignment='center'):
        st.plotly_chart(mdf_chart(histories), width=850, height=560, key=prefix+'_mdf')
    st.caption('Stars retain their birth metallicity. The model weights locked stellar mass; for a fixed IMF and long-lived mass interval, this also traces surviving star counts. The observed histogram counts stars. No observational selection, stellar lifetimes, or abundance errors are modeled; this is a teaching comparison, not a fitted population model.')
    rows = []
    for name, h in histories.items():
        rows.append({'Model': name, f'Fraction below {threshold:.1f} dex': below_fraction(h),
                     'Final gas fraction': h['gas_fraction'][-1], 'Final gas Z / Z☉': h['metallicity'][-1]/solar})
    if len(histories) == 1:
        row = rows[0]
        a, b, c = st.columns(3)
        a.metric(f'Stars below {threshold:.1f} dex', f'{row[f"Fraction below {threshold:.1f} dex"]:.1%}')
        b.metric('Final gas fraction', f'{row["Final gas fraction"]:.3f}')
        c.metric('Final gas Z / Z☉', f'{row["Final gas Z / Z☉"]:.2f}')
    else:
        st.dataframe(pd.DataFrame(rows), hide_index=True)
    if observed is not None:
        st.caption(f'Observed fraction below {threshold:.1f} dex: {np.mean(observed < threshold):.1%} (on the {abundance} scale).')
    a, b = st.columns(2)
    a.plotly_chart(chart(histories, 'time', 'metallicity', 'Time (Gyr)', 'Gas Z / Z☉', solar), width='stretch', key=prefix+'_zt')
    b.plotly_chart(chart(histories, 'time', 'gas', 'Time (Gyr)', 'Gas mass / initial gas mass'), width='stretch', key=prefix+'_gas')
    with st.expander('Metallicity versus gas fraction, stellar mass, and star formation'):
        st.plotly_chart(chart(histories, 'gas_fraction', 'metallicity', 'Gas fraction μ = Mg / (Mg + M★)', 'Gas Z / Z☉', solar), width='stretch', key=prefix+'_zmu')
        a, b = st.columns(2)
        a.plotly_chart(chart(histories, 'time', 'stars', 'Time (Gyr)', 'Locked stellar mass / initial gas mass'), width='stretch', key=prefix+'_stars')
        b.plotly_chart(chart(histories, 'time', 'sfr', 'Time (Gyr)', 'SFR / initial gas mass (Gyr⁻¹)'), width='stretch', key=prefix+'_sfr')
    frames = []
    for name,h in histories.items():
        df = pd.DataFrame(h).rename(columns={'time':'time_gyr', 'metallicity':'Z'})
        df.insert(0, 'model', name)
        for key,value in vars(params[name]).items():
            df['parameter_'+key] = value
        df['solar_Z'] = solar
        frames.append(df)
    st.download_button('Download model histories (CSV)', pd.concat(frames).to_csv(index=False), prefix+'_chemical_evolution.csv', 'text/csv', key=prefix+'_download')

single, compare, theory = st.tabs(['Single model', 'Compare models', 'Equations & activities'])
with single:
    if 'single_model' not in st.session_state:
        st.session_state.single_model = NAMES[0]
    def choose_model(name):
        st.session_state.single_model = name
    for col, name in zip(st.columns(4), NAMES):
        col.button(name, key='choose_'+name, type='primary' if st.session_state.single_model == name else 'secondary',
                   on_click=choose_model, args=(name,), width='stretch')
    name = st.session_state.single_model
    st.write(DESCRIPTIONS[name])
    st.info('Explore: does this model produce too many metal-poor stars compared with the observed sample?')
    equations_slot = st.container()
    params = model_parameters([name], 'single')
    with equations_slot:
        equation_panel(params)
    display_results(params, 'single')
with compare:
    selected = st.multiselect('Models to compare', NAMES, default=NAMES)
    st.caption('Models share the sidebar physics and elapsed time. Model-specific controls below are independent of the Single model tab.')
    equations_slot = st.container()
    params = model_parameters(selected, 'compare')
    if params:
        with equations_slot:
            equation_panel(params)
    display_results(params, 'compare')
with theory:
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
    st.markdown(f'''### Observed solar-neighborhood reference
The default overlay retrieves **Casagrande et al. (2011), Geneva–Copenhagen Survey**, from VizieR catalog `J/A+A/530/A138/catalog`: IRFM sample (`pedig = irfm`), parallax ≥ 25 mas (nominal distance ≤ 40 pc), finite `[M/H]`. It is an unweighted nearby subset, **not** the paper's selection-corrected MDF or a complete census of surviving stars. It includes F/G dwarfs with different lifetimes, and is not restricted to an unevolved long-lived mass interval. Population selection, vertical structure, radial migration, and abundance uncertainties affect the comparison.

This is a **2011 reference**, not a recent survey MDF. It is retrieved on demand and cached for one hour. If retrieval fails, no observational data are fabricated. Upload a CSV to use a newer sample. Uploaded samples receive no quality or completeness cuts; prepare those before upload.

[Paper]({REFERENCE}) · [Catalog](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/530/A138). This app uses the VizieR catalogue access tool, CDS, Strasbourg, France ([DOI](https://doi.org/10.26093/cds/vizier)).

### Reading the MDF
The model counts the mass locked in long-lived stars **and remnants**; under a fixed IMF, its relative distribution traces counts within a fixed mass interval whose stars all survive. It does not explicitly evolve individual stellar lifetimes. The observed reference uses star counts, so the overlay illustrates shape differences rather than a precision test.

Model histograms are normalized by total locked stellar mass, observed histograms by total sample size. Bins use the full displayed range, including the low-metallicity tail; the initial view zooms to −2.5 dex and above. Zoom out to inspect the tail. No metallicity zero-point shift, observational broadening, or Gaussian surrogate is applied.
''')
