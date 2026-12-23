# PYMOL SCRIPT TO VISUALIZE CONTACT RESIDUES AT INCREASING DISTANCES 

color red, chain A
color blue, chain B
color green, chain C
color yellow, chain D

# BASE CASE : DISTANCE BETWEEN CHAIN A AND CHAIN B

#Checking the number of residues 

for d in [3, 4, 5, 6, 7, 8, 9, 10]:
    cmd.select("temp", "byres (chain A within %s of chain B)" % d)
    stored.res = set()
    cmd.iterate("temp and name CA", "stored.res.add(resi)")
    print("Distance:", d, "A - Residues:", len(stored.res))
    cmd.delete("temp")


# Coloring the residues at an increasing distance

select contacts_AB, (chain A within 4 of chain B)
select contacts_BA, (chain B within 4 of chain A)

select interface_AB, byres (contacts_AB or contacts_BA)
show sticks, interface_AB
color white, interface_AB

# Repeat for other chains 
