for args in "2 2 8 5" "3 2 8 6" "3 3 9 6" "2 4 11 6" "3 4 11 6" "3 5 12 7" "3 6 12 7" "3 7 13 7" "3 8 15 8"; do
  echo "== m d rmax lmax: $args"; timeout 1500 python3 search_general.py $args | tail -4
done
