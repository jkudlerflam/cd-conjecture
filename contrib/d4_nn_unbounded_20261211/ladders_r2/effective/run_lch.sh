#!/bin/bash
# label-chain compressibility scans for the fitted couplings (data/lch_*.txt)
export OMP_NUM_THREADS=1
python3 lc_hessian.py 4 150 '[1.86,-0.725,0.865,-0.725]' '[0,-2.635,-2.095,-2.635]' 16,24,32,48 > data/lch_fit_m4_sym.txt 2>&1
python3 lc_hessian.py 4 150 '[1.86,0.725,0.865,-2.175]' '[0,-2.635,-2.095,-2.635]' 16,24,32,48 > data/lch_fit_m4_chiral.txt 2>&1
python3 lc_hessian.py 5 150 '[2.1817,-3.2077,-0.4414,-0.4414,-3.2077]' '[0,-6.657,-5.5521,-5.5521,-6.657]' 20,30,40 > data/lch_fit_m5_sym.txt 2>&1
python3 lc_hessian.py 5 150 '[2.1817,-1.1377,-0.1254,-0.7574,-5.2777]' '[0,-6.696,-5.595,-5.595,-6.696]' 20,30,40 > data/lch_fit_m5_chiral.txt 2>&1
python3 lc_hessian.py 6 150 '[2.618,-4.5526,-2.1459,-1.5817,-2.1459,-4.5526]' '[0,-8.2571,-7.2773,-7.092,-7.2773,-8.2571]' 18,24,36 > data/lch_fit_m6_sym.txt 2>&1
python3 lc_hessian.py 6 150 '[2.618,-1.5426,-0.7859,-1.5817,-3.5059,-7.5626]' '[0,-8.302,-7.327,-7.092,-7.327,-8.302]' 18,24,36 > data/lch_fit_m6_chiral.txt 2>&1
