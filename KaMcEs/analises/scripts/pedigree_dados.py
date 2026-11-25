# -*- coding: utf-8 -*-
# Pedigree lido da figura original: filho -> genitores (POJ213 entra duas vezes em CP726)
PED = {
 "SP80-3280": ["H57-5028", "SP71-1088"],
 "H57-5028": ["H49-134", "POLYCROSS3"],
 "H49-134": ["POLYCROSS2", "H44-3113"],
 "H44-3113": ["POLYCROSS1", "H32-8560"],
 "H32-8560": ["CO213", "POJ2878"],
 "CO213": ["KANSAR", "POJ213"],
 "POJ2878": ["POJ2364", "EK28"],
 "EK28": ["EK2", "POJ100"],
 "EK2": ["LAHAINA", "FIDJI"],
 "POJ2364": ["POJ100", "KASSOER"],
 "POJ100": ["BANDJARMASIN HITAM", "LOETHER"],
 "KASSOER": ["GLAGAH", "BLACK CHERIBON"],
 "POJ213": ["BLACK CHERIBON", "CHUNNEE"],
 "SP71-1088": ["CP53-76", "CP55-30"],
 "CP53-76": ["F36-819", "CP36-46"],
 "F36-819": ["POJ2878", "F31-952"],
 "CP36-46": ["CP1165", "POJ2725"],
 "CP1165": ["CP670"],
 "CP670": ["POJ213"],
 "POJ2725": ["POJ2364", "EK28"],
 "CP55-30": ["CP43-64", "CP44-154"],
 "CP43-64": ["CP36-138", "CP27-108"],
 "CP36-138": ["28 NG 251", "WHITE TRANSPARENT"],
 "F31-952": ["CP27-108", "CO281"],
 "CP27-108": ["CP726", "POJ2364"],
 "CP726": ["POJ213", "POJ213"],
 "CP44-154": ["US1694", "CO281"],
 "US1694": ["POJ213"],
 "CO281": ["POJ213", "CO206"],
 "CO206": ["ASHY MAURITIUS", "?"],
}
TIPO = {n: "melhoramento" for n in PED}
TIPO["SP80-3280"] = "alvo"
TIPO["KASSOER"] = "natural"
for n in ["POLYCROSS1", "POLYCROSS2", "POLYCROSS3"]: TIPO[n] = "melhoramento"
for n in ["LAHAINA", "FIDJI", "BANDJARMASIN HITAM", "LOETHER", "BLACK CHERIBON", "WHITE TRANSPARENT", "ASHY MAURITIUS"]: TIPO[n] = "officinarum"
for n in ["GLAGAH", "?"]: TIPO[n] = "spontaneum"
for n in ["KANSAR", "CHUNNEE"]: TIPO[n] = "barberi"
TIPO["28 NG 251"] = "robustum"
ROT = {"POLYCROSS1": "Policruzamento\n1", "POLYCROSS2": "Policruzamento\n2", "POLYCROSS3": "Policruzamento\n3",
 "KANSAR": "Kansar", "LAHAINA": "Lahaina", "FIDJI": "Fidji", "BANDJARMASIN HITAM": "Bandjarmasin\nHitam",
 "LOETHER": "Loether", "KASSOER": "Kassoer", "GLAGAH": "Glagah", "BLACK CHERIBON": "Black\nCheribon",
 "CHUNNEE": "Chunnee", "ASHY MAURITIUS": "Ashy\nMauritius", "WHITE TRANSPARENT": "White\nTransparent"}
ARESTAS = [(g, f) for f, gs in PED.items() for g in gs]   # genitor -> filho
assert set(TIPO) == set(PED) | {g for gs in PED.values() for g in gs}
