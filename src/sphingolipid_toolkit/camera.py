"""Optional CAMERA isotope annotation on individual injections and MS1 scans."""
from __future__ import annotations

from collections import defaultdict
import logging
import math
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


ISOTOPE_COLUMN = 'Suspected isotope'
ISOTOPE_SETTINGS = 'CAMERA findIsotopes, M+1/M+2, 5 ppm, 0 Da, filter=TRUE; advisory only'
PEAK_FIELDS = ('source_path', 'polarity', 'xcms_peak_id', 'feature_mz', 'xcms_rt_min',
               'rt_min', 'rt_max', 'xcms_peak_height', 'apex_rt_min', 'apex_intensity')


def isotope_charge(adduct, polarity):
    match = re.fullmatch(r'\[M[^\[\]]*\]([123]?)([+-])', str(adduct))
    if match and pd.notna(polarity) and match[2] == polarity:
        return int(match[1] or '1')
    return None


class IsotopeScreen:
    """Collect numeric inputs for a single R process, keeping injections separate."""

    def __init__(self):
        self.peaks = []
        self.scans = []
        self.targets = defaultdict(list)
        self.linked = set()
        self.status = 'No eligible MS1 groups'

    def add_features(self, rows, features):
        if features is None or not set(PEAK_FIELDS[:-2]).issubset(features) or rows.empty:
            return
        for (path, mode), group in features.groupby(['source_path', 'polarity'], sort=False):
            hits = rows.loc[rows.source_path.eq(path) & rows.polarity.eq(mode) & rows.xcms_peak_id.notna()]
            if hits.empty:
                continue
            peaks = group[['feature_mz', 'xcms_rt_min', 'rt_min', 'rt_max', 'xcms_peak_height']].copy()
            peaks.columns = ['mz', 'rt', 'rtmin', 'rtmax', 'maxo']
            # Merged centWave peaks only have a measured apex.
            for field, source in [('rt', 'apex_rt_min'), ('maxo', 'apex_intensity')]:
                if source in group:
                    peaks[field] = peaks[field].fillna(group[source])
            peaks = peaks.apply(pd.to_numeric, errors='coerce')
            peaks = peaks.loc[np.isfinite(peaks).all(axis=1) & peaks.maxo.gt(0)]
            peaks[['rt', 'rtmin', 'rtmax']] *= 60.
            if len(peaks) < 2:
                continue
            batch = len(self.peaks) + 1
            keys = dict(zip(group.loc[peaks.index, 'xcms_peak_id'], range(1, len(peaks) + 1)))
            selected = set()
            for row in hits.itertuples():
                pos = keys.get(row.xcms_peak_id)
                charge = isotope_charge(row.adduct, mode)
                if pos and charge:
                    self.targets[batch, pos, charge].append(row.Index)
                    self.linked.add(row.Index)
                    selected.add(row.xcms_peak_id)
            if selected:
                target = group.loc[peaks.index, 'xcms_peak_id'].isin(selected)
                self.peaks.append(peaks.assign(batch=batch, polarity=mode, target=target))

    def add_scan(self, survey, observed, charge, mode, indices):
        """Targeted and unlinked hits use the measured MS1 spectrum at the anchor."""
        rt, masses, intensity = survey
        if charge not in (1, 2, 3) or not len(masses) or not math.isfinite(observed) or observed <= 0:
            return
        pos = np.searchsorted(masses, observed)
        child = min(range(max(0, pos-1), min(len(masses), pos+1)), key=lambda k: abs(masses[k]-observed))
        if abs(masses[child]-observed) > observed * 5e-6:
            return
        # Retain local isotope candidates for CAMERA, without any intensity cut.
        step = 1.00335483507 / charge
        low = masses[child] - step
        lo = masses.searchsorted(low - low * 5e-6)
        hi = masses.searchsorted(low + low * 5e-6, side='right')
        if hi <= lo:
            return
        start = masses.searchsorted(masses[child] - 3 * step - observed * 5e-6)
        batch = -len(self.scans) - 1
        self.scans.append(pd.DataFrame(dict(mz=masses[start:child+1], maxo=intensity[start:child+1],
                                            rt=rt*60, batch=batch, polarity=mode)))
        self.targets[batch, child-start+1, charge].extend(indices)

    def run(self, rscript=None):
        from .untargeted import find_rscript, RscriptUnavailable

        groups = self.peaks + self.scans
        if not groups:
            return {}
        try:
            executable = find_rscript(rscript)
            with TemporaryDirectory(prefix='sphingo_isotopes_') as tmp:
                root = Path(tmp)
                data = pd.concat(groups, ignore_index=True)
                # R only receives numeric peak measurements, batch numbers and polarity.
                data.to_csv(root / 'input.csv', index=False)
                options = {}
                if os.name == 'nt':
                    options.update(creationflags=subprocess.CREATE_NO_WINDOW,
                                   env=dict(os.environ, TMPDIR='.', TMP='.', TEMP='.'))
                script = Path(__file__).with_name('r').joinpath('camera_isotopes.R')
                process = subprocess.run([str(executable), '--vanilla', '-'], cwd=root,
                                         input=script.read_bytes(), stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, **options)
                if process.returncode == 42:
                    raise RscriptUnavailable('R package CAMERA is unavailable')
                if process.returncode:
                    raise RuntimeError(process.stdout.decode('utf-8', errors='replace')[-500:])
                pairs = pd.read_csv(root / 'pairs.csv')
                self.status = ISOTOPE_SETTINGS
                labels = {}
                for pair in pairs.itertuples():
                    keys = self.targets.get((pair.batch, pair.child, pair.charge), ())
                    if keys and pair.order in (1, 2) and math.isfinite(pair.mz):
                        labels.update(dict.fromkeys(keys, f'M+{pair.order} (m/z {pair.mz:.4f})'))
                return labels
        except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as exc:
            self.status = 'Unavailable: CAMERA isotope annotation skipped'
            logging.getLogger(__name__).warning('%s. %s', self.status, exc)
            return {}
