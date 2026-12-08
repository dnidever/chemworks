"""Observed MDF input. No synthetic substitute is used for unavailable data."""
from io import StringIO
from urllib.parse import urlencode
from urllib.request import urlopen, Request
import numpy as np
import pandas as pd

CATALOG = 'J/A+A/530/A138/catalog'
REFERENCE = 'https://doi.org/10.1051/0004-6361/201016276'


def parse_gcs_tsv(text):
    """Parse VizieR ASU TSV including its unit and separator rows."""
    if '#Table' not in text or '#INFO' in text and 'Error' in text:
        raise ValueError('VizieR did not return a catalog table.')
    table = pd.read_csv(StringIO(text), sep='\t', comment='#', dtype=str)
    table.columns = table.columns.str.strip()
    required = ['pedig', 'plx', '[M/H]']
    if not set(required).issubset(table.columns):
        raise ValueError('The catalog response is missing the expected columns.')
    mh = pd.to_numeric(table['[M/H]'], errors='coerce')
    plx = pd.to_numeric(table['plx'], errors='coerce')
    # An explicitly defined nearby subset, not the paper's corrected MDF.
    mask = (table['pedig'].str.strip() == 'irfm') & (plx >= 25) & np.isfinite(mh)
    values = mh[mask].to_numpy(dtype=float)
    if len(values) == 0:
        raise ValueError('No valid IRFM stars within 40 pc were returned.')
    return values


def load_gcs():
    """Retrieve the catalog from CDS with a mirror fallback; caller caches."""
    query = urlencode({'-source': CATALOG, '-out': 'pedig,plx,[M/H]',
                       '-out.max': '20000', 'plx': '>=25', 'pedig': 'irfm'})
    for host in ['vizier.cds.unistra.fr', 'vizier.cfa.harvard.edu']:
        try:
            request = Request(f'https://{host}/viz-bin/asu-tsv?{query}',
                              headers={'User-Agent': 'ChemWorks teaching app'})
            with urlopen(request, timeout=8) as response:
                return parse_gcs_tsv(response.read().decode('utf-8'))
        except (OSError, ValueError, UnicodeError):
            continue
    raise ValueError('The observed catalog could not be retrieved from VizieR. Try again later or upload a CSV.')


def parse_uploaded_metallicities(file):
    """Read one metallicity per row, preferring total metallicity over iron."""
    table = pd.read_csv(file)
    for column in ['[M/H]', 'mh', '[Fe/H]', 'feh']:
        if column in table:
            values = pd.to_numeric(table[column], errors='coerce').to_numpy()
            values = values[np.isfinite(values)]
            if not len(values):
                raise ValueError('The metallicity column contains no finite values.')
            return values, ('[Fe/H]' if column in ['[Fe/H]', 'feh'] else '[M/H]')
    raise ValueError('Use a CSV column named [M/H], mh, [Fe/H], or feh.')
