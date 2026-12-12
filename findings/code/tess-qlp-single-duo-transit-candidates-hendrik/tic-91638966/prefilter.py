"""Vorauswahl für Nachprüfstufe A.
Aufruf: python3 prefilter.py CANDS.parquet OUT.parquet
Kriterien (Einschätzung, nicht hart physikalisch):
 - Einzel: SNR >= 10; Doppel: beide SNR >= 7,5, Abstand >= 10 d, Tiefen- und Dauerverhältnis <= 2
 - Rp <= 25 R_Erde (aus TIC-Radius), kein gleichzeitiges Ereignis bei Nachbarstern (< 3'),
   höchstens 1 Ereignis in der invertierten LC, Stern ist kein TOI (TOIs zählen separat)
"""
import sys
import numpy as np, pandas as pd

C = pd.read_parquet(sys.argv[1])
ok = (C.rp_re <= 25) & (C.n_nb_gleichz == 0) & (C.n_null <= 1) & ~C.ist_toi
d = C.typ == 'doppel'
ok &= ~d | ((C.dt.fillna(0) >= 10) & (C.dep_ratio.fillna(9) <= 2) & (C.dur_ratio.fillna(9) <= 2))
# Doppel: beide Ereignisse müssen die Bedingungen erfüllen
X = C[ok]
bad = X[X.typ == 'doppel'].groupby('tic').size()
X = X[(X.typ == 'einzel') | X.tic.isin(bad[bad == 2].index)]
X.to_parquet(sys.argv[2])
print(X.typ.value_counts().to_dict(), 'Sterne', X.tic.nunique())
