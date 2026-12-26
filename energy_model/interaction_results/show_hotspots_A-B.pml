# PyMOL script for pair A-B: hotspots and their specific interactions
# Run it with:  @show_hotspots_A-B.pml  in the PyMOL command line (after cd to this folder)
# Scenes: sc_salt, sc_hbond, sc_hydrophobic, sc_clash (all contacts) and one sc_<chain><resi> per focus residue
reinitialize
load 2vgb_pymol.pdb, pklr
bg_color white
hide everything
show cartoon, chain A+B
color tv_red, chain A
color tv_blue, chain B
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

select hot, (pklr and chain A and resi 454+465) or (pklr and chain B and resi 454+465)
distance dist_hbond, (pklr and chain A and resi 465 and name NZ), (pklr and chain B and resi 446 and name O)
distance dist_hbond, (pklr and chain A and resi 465 and name O), (pklr and chain B and resi 448 and name N)
distance dist_hbond, (pklr and chain B and resi 465 and name NZ), (pklr and chain A and resi 446 and name O)
distance dist_hbond, (pklr and chain B and resi 465 and name O), (pklr and chain A and resi 448 and name N)
color orange, dist_hbond
select sel_hbond, (pklr and chain A and resi 446+448+465) or (pklr and chain B and resi 446+448+465)
distance dist_hydrophobic, (pklr and chain A and resi 454 and name CG1), (pklr and chain B and resi 462 and name CB)
distance dist_hydrophobic, (pklr and chain A and resi 454 and name CG1), (pklr and chain B and resi 570 and name CG2)
distance dist_hydrophobic, (pklr and chain B and resi 454 and name CG1), (pklr and chain A and resi 462 and name CB)
distance dist_hydrophobic, (pklr and chain B and resi 454 and name CG1), (pklr and chain A and resi 570 and name CG2)
distance dist_hydrophobic, (pklr and chain A and resi 454 and name CG1), (pklr and chain B and resi 553 and name CD)
color gray50, dist_hydrophobic
hide labels, dist_hydrophobic
select sel_hydrophobic, (pklr and chain A and resi 454+462+570) or (pklr and chain B and resi 454+462+553+570)
distance dist_fA465, (pklr and chain A and resi 465 and name NZ), (pklr and chain B and resi 446 and name O)
distance dist_fA465, (pklr and chain A and resi 465 and name O), (pklr and chain B and resi 448 and name N)
color magenta, dist_fA465
select foc_A465, (pklr and chain A and resi 465) or (pklr and chain B and resi 446+448)
distance dist_fB454_h, (pklr and chain B and resi 454 and name CG1), (pklr and chain A and resi 462 and name CB)
distance dist_fB454_h, (pklr and chain B and resi 454 and name CG1), (pklr and chain A and resi 570 and name CG2)
color gray50, dist_fB454_h
hide labels, dist_fB454_h
select foc_B454, (pklr and chain A and resi 462+570) or (pklr and chain B and resi 454)
distance dist_clash, (pklr and chain A and resi 442 and name NH2), (pklr and chain B and resi 442 and name NH2)
distance dist_clash, (pklr and chain A and resi 442 and name CZ), (pklr and chain B and resi 442 and name NH2)
distance dist_clash, (pklr and chain B and resi 442 and name CZ), (pklr and chain A and resi 442 and name NH2)
color black, dist_clash
select sel_clash, (pklr and chain A and resi 442) or (pklr and chain B and resi 442)

# ---- scene: hbond
disable dist_clash
disable dist_fA465
disable dist_fB454_h
disable dist_hbond
disable dist_hydrophobic
enable dist_hbond
hide sticks
hide labels, pklr
show sticks, sel_hbond
label sel_hbond and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_hbond, 4
scene sc_hbond, store

# ---- scene: hydrophobic
disable dist_clash
disable dist_fA465
disable dist_fB454_h
disable dist_hbond
disable dist_hydrophobic
enable dist_hydrophobic
hide sticks
hide labels, pklr
show sticks, sel_hydrophobic
label sel_hydrophobic and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_hydrophobic, 4
scene sc_hydrophobic, store

# ---- scene: focus A465
disable dist_clash
disable dist_fA465
disable dist_fB454_h
disable dist_hbond
disable dist_hydrophobic
enable dist_fA465
hide sticks
hide labels, pklr
show sticks, foc_A465
label foc_A465 and name CA, "%s%s:%s" % (resn, resi, chain)
zoom foc_A465, 4
scene sc_A465, store

# ---- scene: focus B454
disable dist_clash
disable dist_fA465
disable dist_fB454_h
disable dist_hbond
disable dist_hydrophobic
enable dist_fB454_h
hide sticks
hide labels, pklr
show sticks, foc_B454
label foc_B454 and name CA, "%s%s:%s" % (resn, resi, chain)
zoom foc_B454, 4
scene sc_B454, store

# ---- scene: clash
disable dist_clash
disable dist_fA465
disable dist_fB454_h
disable dist_hbond
disable dist_hydrophobic
enable dist_clash
hide sticks
hide labels, pklr
show sticks, sel_clash
label sel_clash and name CA, "%s%s:%s" % (resn, resi, chain)
zoom sel_clash, 4
scene sc_clash, store

scene sc_hbond, recall

# To save a figure (choose a scene, rotate/zoom, then):
#   png fig_A-B_hbond.png, width=1800, height=1400, dpi=300, ray=1
