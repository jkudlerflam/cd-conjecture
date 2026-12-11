for L in 12 13 14 15 16; do for k in "1 1 rand" "2 0.001 rand" "3 1 diag" "4 1 rank1" "5 1 sparse"; do timeout 900 python3 split_literal.py full 3 $L $k; done; done
for L in 15 16 17; do for k in "1 1 rand" "3 1 diag" "4 1 rank1" "5 1 sparse"; do timeout 1500 python3 split_literal.py full 4 $L $k; done; done
