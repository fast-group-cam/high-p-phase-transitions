# Fig. S12: side view of the diamond anvil cell (water bilayer between
# F-terminated diamond (111) slabs), shown as a 2 x 2 in-plane supercell.
# Reads the relaxed FHI-aims geometry, writes renders/cell_2x2x1.xyz and
# renders it to renders/FigS12.tga.
#
# Run from this folder via render_all.sh:
#   vmd -dispdev text -eofexit -args <geometry.in> <W> <H> < render_figS12.tcl

proc read_geometry_in {path} {
    # returns {lattice atoms}: lattice = 3 vectors, atoms = {el x y z} entries
    set lat {}
    set atoms {}
    set fh [open $path r]
    foreach line [split [read $fh] "\n"] {
        set p [regexp -all -inline {\S+} $line]
        switch -- [lindex $p 0] {
            lattice_vector { lappend lat [lrange $p 1 3] }
            atom           { lappend atoms [list [lindex $p 4] {*}[lrange $p 1 3]] }
        }
    }
    close $fh
    if {[llength $lat] != 3} { error "expected 3 lattice vectors in $path" }
    return [list $lat $atoms]
}

proc write_supercell {lat atoms nx ny outfile} {
    foreach {a b} $lat break
    set out {}
    for {set i 0} {$i < $nx} {incr i} {
        for {set j 0} {$j < $ny} {incr j} {
            foreach at $atoms {
                foreach {el x y z} $at break
                set x [expr {$x + $i*[lindex $a 0] + $j*[lindex $b 0]}]
                set y [expr {$y + $i*[lindex $a 1] + $j*[lindex $b 1]}]
                set z [expr {$z + $i*[lindex $a 2] + $j*[lindex $b 2]}]
                lappend out [format "%s %.8f %.8f %.8f" $el $x $y $z]
            }
        }
    }
    set fh [open $outfile w]
    puts $fh [llength $out]
    puts $fh "diamond anvil cell, ${nx}x${ny}x1 supercell"
    puts $fh [join $out "\n"]
    close $fh
}

proc draw_bonds {mol el1 el2 cutoff radius same} {
    set s1 [atomselect $mol "name $el1"]
    set s2 [atomselect $mol "name $el2"]
    if {[$s1 num] == 0 || [$s2 num] == 0} { $s1 delete; $s2 delete; return }
    set c [measure contacts $cutoff $s1 $s2]
    $s1 delete; $s2 delete
    set all [atomselect $mol all]
    set pos [$all get {x y z}]
    $all delete
    foreach i [lindex $c 0] j [lindex $c 1] {
        if {$same && $i >= $j} continue
        draw cylinder [lindex $pos $i] [lindex $pos $j] radius $radius filled yes resolution 50
    }
}

proc main {} {
    global argv
    foreach {GEOM W H} $argv break

    # supercell, bond cutoffs (A), bond radius, zoom
    set NX 2
    set NY 2
    set BOND_RADIUS 0.07
    set VIEW_SCALE 1.6

    foreach {lat atoms} [read_geometry_in $GEOM] break
    write_supercell $lat $atoms $NX $NY renders/cell_2x2x1.xyz

    color change rgb 2 0.38 0.38 0.38   ;# C
    color change rgb 7 0.18 0.78 0.42   ;# F
    color change rgb 1 0.84 0.10 0.10   ;# O
    color change rgb 8 0.88 0.88 0.88   ;# H

    display projection Orthographic
    color Display Background white
    axes location Off
    display depthcue off
    display shadows off
    display ambientocclusion on
    display aoambient 0.80
    display aodirect 0.35
    light 0 on
    light 1 on
    light 2 off
    light 3 off
    material change ambient   AOShiny 0.25
    material change diffuse   AOShiny 0.70
    material change specular  AOShiny 0.45
    material change shininess AOShiny 0.55
    display nearclip set 0
    display farclip  set 100

    mol new renders/cell_2x2x1.xyz type xyz autobonds off waitfor all
    set mol [molinfo top]
    mol delrep 0 $mol
    foreach {el r cid} {C 0.42 2  F 0.55 7  O 0.72 1  H 0.44 8} {
        mol representation CPK $r 0.30 100 100
        mol color ColorID $cid
        mol selection "name $el"
        mol material AOShiny
        mol addrep $mol
    }

    draw color black
    draw_bonds $mol C C 1.65 $BOND_RADIUS 1
    draw_bonds $mol C F 1.35 $BOND_RADIUS 0
    draw_bonds $mol O H 1.15 $BOND_RADIUS 0
    draw_bonds $mol C H 1.20 $BOND_RADIUS 0
    draw_bonds $mol F H 1.20 $BOND_RADIUS 0

    # side view, slightly tilted (5 deg) so the rows of atoms behind are visible
    display resize $W $H
    display update
    display resetview
    rotate y by 90
    rotate x by -5
    rotate z by 90
    scale by $VIEW_SCALE
    display update
    render TachyonInternal renders/FigS12.tga
}

if {[catch main err]} {
    puts "ERROR: $err"
} else {
    puts FINISHED
}
quit
