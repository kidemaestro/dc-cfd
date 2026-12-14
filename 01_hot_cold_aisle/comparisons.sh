#!/bin/bash
# Side-by-side figures of the scenario runs. Needs the runs made by studies.sh; output in comparisons/.
PY="${PY:-python3}"
cd "$(dirname "$0")" || exit 1
$PY compare.py --runs legacy:5 ai14:14.3 ai29:28.6 baseline:43 --xlabel "AI rack power (kW)" --unit kW \
    --out power_sweep --title "How much AI can a legacy 5 kW row take?"
$PY compare.py --runs baseline:6.6 air7p5:7.5 air8p5:8.5 air10:10 --xlabel "Supply airflow (m3/s)" --unit "m3/s" \
    --out airflow_sweep --title "Can more supply air fix it?"
$PY compare.py --runs "baseline:Do nothing" "air8p5:More air (8.5 m3/s)" "cac:Cold-aisle containment" \
    "hac:Hot-aisle containment" "rdhx:Rear-door cooler" --xlabel "" --out fixes --title "Ways to make the 43 kW rack fit"
$PY compare.py --runs "baseline:43 kW air-cooled" "liq135:135 kW, 90 % to water" "liq135_l85:135 kW, 85 % to water" \
    "liq227:227 kW, 96 % to water" \
    --xlabel "Rack in slot A4" --out liquid --title "What a liquid-cooled rack still does to the room air" \
    --subtitle "135 kW rack: 10 % to air is the lowest vendor figure; 15 % follows from \"85 % liquid-cooled\". 15 K air-side rise."
$PY compare.py --runs leg25:25 legacy:40 leg56:56 leg100:100 --xlabel "Tile open area (%)" --unit % \
    --out tiles_legacy --title "Legacy room: how much the floor-tile open area moves the answer"
$PY compare.py --runs "leg25:Reference (0.15 m layer, factor 1.0)" "leg25_h10:Thinner layer (0.10 m)" "leg25_h30:Thicker layer (0.30 m)" \
    "leg25_c16:Momentum factor 1.6" --xlabel "" --out tile_settings --title "Legacy room, 25 % open tiles: only the floor-tile model changes" \
    --subtitle "Force-layer thickness and strength: ASHRAE RFP 1956-TRP notes that earlier projects never defined them."
