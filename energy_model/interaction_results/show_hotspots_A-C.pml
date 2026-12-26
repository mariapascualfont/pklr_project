# PyMOL script for pair A-C: hotspots and their specific interactions
# Run it with:  @show_hotspots_A-C.pml  in the PyMOL command line (after cd to this folder)
# Scenes: sc_salt, sc_hbond, sc_hydrophobic, sc_clash (all contacts) and one sc_<chain><resi> per focus residue
reinitialize
load 2vgb_pymol.pdb, pklr
bg_color white
hide everything
show cartoon, chain A+C
color tv_red, chain A
color tv_green, chain C
util.cnc pklr
set cartoon_transparency, 0.6
set depth_cue, 0
set ray_trace_fog, 0
set label_color, black
set label_size, 16
set label_outline_color, white
set label_position, (0, 0, 4)
set dash_gap, 0.3
set dash_radius, 0.08
set stick_radius, 0.2
set ray_opaque_background, on

select hot, (pklr and chain A and resi 70+78+79+81+321+348+350+351+385+427+440) or (pklr and chain C and resi 70+77+78+81+221+321+348+350+351+385+427)
distance dist_salt, (pklr and chain A and resi 81 and name OE1), (pklr and chain C and resi 348 and name NZ)
distance dist_salt, (pklr and chain A and resi 321 and name NZ), (pklr and chain C and resi 77 and name OD1)
distance dist_salt, (pklr and chain A and resi 321 and name NZ), (pklr and chain C and resi 77 and name OD2)
distance dist_salt, (pklr and chain A and resi 348 and name NZ), (pklr and chain C and resi 81 and name OE1)
distance dist_salt, (pklr and chain A and resi 348 and name NZ), (pklr and chain C and resi 427 and name OE1)
distance dist_salt, (pklr and chain A and resi 348 and name NZ), (pklr and chain C and resi 427 and name OE2)
distance dist_salt, (pklr and chain A and resi 385 and name NH1), (pklr and chain C and resi 221 and name OD1)
distance dist_salt, (pklr and chain A and resi 385 and name NH2), (pklr and chain C and resi 221 and name OD1)
distance dist_salt, (pklr and chain A and resi 427 and name OE1), (pklr and chain C and resi 348 and name NZ)
distance dist_salt, (pklr and chain A and resi 427 and name OE2), (pklr and chain C and resi 348 and name NZ)
distance dist_salt, (pklr and chain C and resi 321 and name NZ), (pklr and chain A and resi 77 and name OD1)
color magenta, dist_salt
select sel_salt, (pklr and chain A and resi 77+81+321+348+385+427) or (pklr and chain C and resi 77+81+221+321+348+427)
distance dist_hbond, (pklr and chain A and resi 70 and name N), (pklr and chain C and resi 440 and name OE1)
distance dist_hbond, (pklr and chain A and resi 78 and name O), (pklr and chain C and resi 348 and name NZ)
distance dist_hbond, (pklr and chain A and resi 79 and name OD1), (pklr and chain C and resi 317 and name NE2)
distance dist_hbond, (pklr and chain A and resi 79 and name OD2), (pklr and chain C and resi 317 and name NE2)
distance dist_hbond, (pklr and chain A and resi 348 and name NZ), (pklr and chain C and resi 78 and name O)
distance dist_hbond, (pklr and chain A and resi 385 and name N), (pklr and chain C and resi 372 and name OE1)
distance dist_hbond, (pklr and chain A and resi 385 and name NE), (pklr and chain C and resi 337 and name O)
distance dist_hbond, (pklr and chain A and resi 385 and name NE), (pklr and chain C and resi 338 and name O)
distance dist_hbond, (pklr and chain A and resi 385 and name NH2), (pklr and chain C and resi 338 and name O)
distance dist_hbond, (pklr and chain A and resi 440 and name OE1), (pklr and chain C and resi 70 and name N)
distance dist_hbond, (pklr and chain A and resi 440 and name OE2), (pklr and chain C and resi 69 and name N)
distance dist_hbond, (pklr and chain C and resi 385 and name N), (pklr and chain A and resi 372 and name OE1)
distance dist_hbond, (pklr and chain C and resi 385 and name NE), (pklr and chain A and resi 337 and name O)
distance dist_hbond, (pklr and chain C and resi 385 and name NE), (pklr and chain A and resi 338 and name O)
distance dist_hbond, (pklr and chain C and resi 385 and name NH2), (pklr and chain A and resi 338 and name O)
color orange, dist_hbond
select sel_hbond, (pklr and chain A and resi 70+78+79+337+338+348+372+385+440) or (pklr and chain C and resi 69+70+78+317+337+338+348+372+385+440)
distance dist_hydrophobic, (pklr and chain A and resi 350 and name CG), (pklr and chain C and resi 392 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 70 and name CD2), (pklr and chain C and resi 362 and name CD1)
distance dist_hydrophobic, (pklr and chain C and resi 350 and name CG), (pklr and chain A and resi 392 and name CB)
distance dist_hydrophobic, (pklr and chain C and resi 78 and name CD), (pklr and chain A and resi 320 and name CG1)
distance dist_hydrophobic, (pklr and chain C and resi 70 and name CD2), (pklr and chain A and resi 362 and name CD1)
distance dist_hydrophobic, (pklr and chain C and resi 70 and name CD2), (pklr and chain A and resi 441 and name CD2)
distance dist_hydrophobic, (pklr and chain A and resi 350 and name CZ), (pklr and chain C and resi 428 and name CB)
distance dist_hydrophobic, (pklr and chain C and resi 78 and name CG2), (pklr and chain A and resi 352 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 351 and name CD2), (pklr and chain C and resi 431 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 78 and name CG2), (pklr and chain C and resi 351 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 78 and name CD), (pklr and chain C and resi 320 and name CG1)
distance dist_hydrophobic, (pklr and chain A and resi 70 and name CD2), (pklr and chain C and resi 441 and name CD2)
distance dist_hydrophobic, (pklr and chain A and resi 350 and name CE2), (pklr and chain C and resi 396 and name CD2)
distance dist_hydrophobic, (pklr and chain C and resi 78 and name CD), (pklr and chain A and resi 344 and name CG2)
distance dist_hydrophobic, (pklr and chain C and resi 350 and name CZ), (pklr and chain A and resi 428 and name CB)
distance dist_hydrophobic, (pklr and chain C and resi 351 and name CD2), (pklr and chain A and resi 431 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 351 and name CB), (pklr and chain C and resi 78 and name CG2)
distance dist_hydrophobic, (pklr and chain A and resi 78 and name CG2), (pklr and chain C and resi 352 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 78 and name CD), (pklr and chain C and resi 344 and name CG2)
distance dist_hydrophobic, (pklr and chain A and resi 351 and name CD2), (pklr and chain C and resi 76 and name CB)
distance dist_hydrophobic, (pklr and chain C and resi 351 and name CD2), (pklr and chain A and resi 76 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 350 and name CE2), (pklr and chain C and resi 431 and name CB)
distance dist_hydrophobic, (pklr and chain C and resi 350 and name CE2), (pklr and chain A and resi 396 and name CD2)
distance dist_hydrophobic, (pklr and chain C and resi 350 and name CE2), (pklr and chain A and resi 431 and name CB)
color gray50, dist_hydrophobic
hide labels, dist_hydrophobic
select sel_hydrophobic, (pklr and chain A and resi 70+76+78+320+344+350+351+352+362+392+396+428+431+441) or (pklr and chain C and resi 70+76+78+320+344+350+351+352+362+392+396+428+431+441)
distance dist_fC350_h, (pklr and chain C and resi 350 and name CG), (pklr and chain A and resi 392 and name CB)
distance dist_fC350_h, (pklr and chain C and resi 350 and name CZ), (pklr and chain A and resi 428 and name CB)
distance dist_fC350_h, (pklr and chain C and resi 350 and name CE2), (pklr and chain A and resi 396 and name CD2)
distance dist_fC350_h, (pklr and chain C and resi 350 and name CE2), (pklr and chain A and resi 431 and name CB)
color gray50, dist_fC350_h
hide labels, dist_fC350_h
select foc_C350, (pklr and chain A and resi 392+396+428+431) or (pklr and chain C and resi 350)
distance dist_fC348, (pklr and chain A and resi 78 and name O), (pklr and chain C and resi 348 and name NZ)
distance dist_fC348, (pklr and chain A and resi 81 and name OE1), (pklr and chain C and resi 348 and name NZ)
distance dist_fC348, (pklr and chain A and resi 427 and name OE1), (pklr and chain C and resi 348 and name NZ)
distance dist_fC348, (pklr and chain A and resi 427 and name OE2), (pklr and chain C and resi 348 and name NZ)
color magenta, dist_fC348
select foc_C348, (pklr and chain A and resi 78+81+427) or (pklr and chain C and resi 348)
distance dist_fA78, (pklr and chain A and resi 78 and name O), (pklr and chain C and resi 348 and name NZ)
color magenta, dist_fA78
distance dist_fA78_h, (pklr and chain A and resi 78 and name CG2), (pklr and chain C and resi 351 and name CB)
distance dist_fA78_h, (pklr and chain A and resi 78 and name CD), (pklr and chain C and resi 320 and name CG1)
distance dist_fA78_h, (pklr and chain A and resi 78 and name CG2), (pklr and chain C and resi 352 and name CB)
distance dist_fA78_h, (pklr and chain A and resi 78 and name CD), (pklr and chain C and resi 344 and name CG2)
color gray50, dist_fA78_h
hide labels, dist_fA78_h
select foc_A78, (pklr and chain A and resi 78) or (pklr and chain C and resi 320+344+348+351+352)
distance dist_clash, (pklr and chain A and resi 347 and name CG), (pklr and chain C and resi 423 and name CB)
distance dist_clash, (pklr and chain A and resi 347 and name O), (pklr and chain C and resi 427 and name CG)
color black, dist_clash
select sel_clash, (pklr and chain A and resi 347) or (pklr and chain C and resi 423+427)

# ---- scene: salt
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_salt
hide sticks
hide labels, pklr
show sticks, sel_salt
label sel_salt and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_salt, 4
scene sc_salt, store

# ---- scene: hbond
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_hbond
hide sticks
hide labels, pklr
show sticks, sel_hbond
label sel_hbond and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_hbond, 4
scene sc_hbond, store

# ---- scene: hydrophobic
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_hydrophobic
hide sticks
hide labels, pklr
show sticks, sel_hydrophobic
label sel_hydrophobic and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_hydrophobic, 4
scene sc_hydrophobic, store

# ---- scene: focus C350
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_fC350_h
hide sticks
hide labels, pklr
show sticks, foc_C350
label foc_C350 and name CA, "%s%s:%s" % (resn, resi, chain)
zoom foc_C350, 4
scene sc_C350, store

# ---- scene: focus C348
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_fC348
hide sticks
hide labels, pklr
show sticks, foc_C348
label foc_C348 and name CA, "%s%s:%s" % (resn, resi, chain)
zoom foc_C348, 4
scene sc_C348, store

# ---- scene: focus A78
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_fA78
enable dist_fA78_h
hide sticks
hide labels, pklr
show sticks, foc_A78
label foc_A78 and name CA, "%s%s:%s" % (resn, resi, chain)
zoom foc_A78, 4
scene sc_A78, store

# ---- scene: clash
disable dist_clash
disable dist_fA78
disable dist_fA78_h
disable dist_fC348
disable dist_fC350_h
disable dist_hbond
disable dist_hydrophobic
disable dist_salt
enable dist_clash
hide sticks
hide labels, pklr
show sticks, sel_clash
label sel_clash and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_clash, 4
scene sc_clash, store

scene sc_salt, recall

# To save a figure (choose a scene, rotate/zoom, then):
#   png fig_A-C_salt.png, width=1800, height=1400, dpi=300, ray=1
