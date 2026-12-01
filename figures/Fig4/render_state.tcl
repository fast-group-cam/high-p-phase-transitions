# Render atoms + |psi|^2 isosurface mesh written by make_scene.py
# (renders/<tag>.xyz + renders/<tag>_draw.tcl) to renders/<tag>.tga.
#
# Run from this folder via render_all.sh:
#   vmd -dispdev text -eofexit -args <tag> <W> <H> < render_state.tcl
# env: VIEW_SCALE, ISO_R, ISO_G, ISO_B, ISO_OPACITY

proc main {} {
    global argv env BOND_RADIUS ISO_COLOR_ID ISO_MATERIAL
    foreach {TAG W H} $argv break
    set BOND_RADIUS 0.07
    set ISO_COLOR_ID 4
    set ISO_MATERIAL IsoMat

    color change rgb 2 0.38 0.38 0.38
    color change rgb 7 0.18 0.78 0.42
    color change rgb 1 0.84 0.10 0.10
    color change rgb 6 0.88 0.88 0.88
    color change rgb 8 1.00 1.00 1.00
    color change rgb 4 $env(ISO_R) $env(ISO_G) $env(ISO_B)

    display projection Orthographic
    color Display Background white
    axes location Off
    display depthcue off
    display shadows off
    display ambientocclusion on
    display aoambient 0.8
    display aodirect 0.35
    material change ambient   AOShiny 0.25
    material change diffuse   AOShiny 0.70
    material change specular  AOShiny 0.45
    material change shininess AOShiny 0.55
    material add IsoMat copy AOShiny
    material change opacity   IsoMat $env(ISO_OPACITY)
    material change specular  IsoMat 0.35
    material change shininess IsoMat 0.40

    mol new renders/${TAG}.xyz type xyz autobonds off waitfor all
    set mol [molinfo top]
    mol delrep 0 $mol
    foreach {el r cid} {C 0.42 2  F 0.55 7  O 0.72 1  H 0.44 6} {
        mol representation CPK $r 0.30 100 100
        mol color ColorID $cid
        mol selection "name $el"
        mol material AOShiny
        mol addrep $mol
    }
    source renders/${TAG}_draw.tcl
    draw_scene_bonds
    draw_scene_mesh

    # The coordinates are already rotated by make_scene.py: default camera,
    # automatic centring, then a fixed zoom.
    display resize $W $H
    display update
    display resetview
    molinfo $mol set rotate_matrix [list {{1 0 0 0} {0 1 0 0} {0 0 1 0} {0 0 0 1}}]
    scale by $env(VIEW_SCALE)
    display update
    render TachyonInternal renders/${TAG}.tga
}

if {[catch main err]} {
    puts "ERROR: $err"
} else {
    puts FINISHED
}
quit
