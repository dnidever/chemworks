from io import StringIO
import unittest
import numpy as np
from unittest.mock import patch
from observations import parse_gcs_tsv, parse_uploaded_metallicities, load_gcs


class ObservationTests(unittest.TestCase):
    def test_gcs_selection_and_missing_values(self):
        text = '''#Table J_A_A_530_A138_catalog:
pedig\tplx\t[M/H]
 \tmas\t[Sun]
-----\t-----\t-----
irfm\t30\t-0.4
clbr\t40\t0.2
irfm\t24\t0.1
irfm\t25\t0.0
irfm\t50\t
'''
        np.testing.assert_allclose(parse_gcs_tsv(text), [-.4, 0])

    def test_error_response_rejected(self):
        with self.assertRaises(ValueError):
            parse_gcs_tsv('<html>Service unavailable</html>')

    def test_uploaded_iron_and_invalid_rows(self):
        values, scale = parse_uploaded_metallicities(StringIO('feh\n-0.5\ninvalid\n0.2\n'))
        np.testing.assert_allclose(values, [-.5, .2])
        self.assertEqual(scale, '[Fe/H]')

    def test_network_failure_reported(self):
        with patch('observations.urlopen', side_effect=OSError('offline')):
            with self.assertRaisesRegex(ValueError, 'could not be retrieved'):
                load_gcs()


if __name__ == '__main__':
    unittest.main()
