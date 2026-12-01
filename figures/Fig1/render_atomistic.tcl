# ============================================================
# render_atomistic.tcl -- atom-resolved top and side views of one phase
#
# Usage (from figures/Fig1):
#   vmd -dispdev text -eofexit -args <phase> < render_atomistic.tcl
#
# The script is fed on stdin (standard VMD batch idiom). With -e instead,
# VMD quits as soon as stdin reaches end-of-file, which can cut the script
# short and leave blank images when it is not run from a terminal.
#
# <phase> is a "name" from fig1_config.json (e.g. f-Sq, a-Ch-BI).
#
# Output (renders/atomistic/):
#   <phase>_top.png   top view, (top_window + 2*margin) Angstrom
#   <phase>_side.png  side view, top_window width + 2*margin by
#                     side_window_height Angstrom
#   <phase>_top.json, <phase>_side.json   scale (px_per_ang) and extent
#
# Oxygen colours: dark red = lower sheet, blue = upper sheet (bilayers);
# monolayers are all dark red. Hydrogens light grey, covalent O-H bonds
# black cylinders, hydrogen bonds black dashed lines.
# ============================================================

# Run from figures/Fig1 (the script arrives on stdin, so [info script] is empty).
source vmd_common.tcl

# All work happens inside procs (VMD echoes every top-level command).
proc setup {} {
global argv FIG1_DIR PHASE PPA WIN_W WIN_H SIDE_H MARGIN BOND_M \
       OH_RADIUS HB_RADIUS HB_DASH HB_GAP OH_CUT OH_MOL HB_CUT SIDE_VIEW \
       BILAYER OUTDIR ATOMS SIDE_DEPTH HB_SAME_LAYER

if {[llength $argv] < 1} {
    puts "Usage (from figures/Fig1): vmd -dispdev text -eofexit -args <phase> < render_atomistic.tcl"
    exit 1
}
set PHASE [lindex $argv 0]

set CFG [load_config]
set PH  [get_phase $CFG $PHASE]
set AC  [dict get $CFG atomistic]
set PA  [dict get $PH atomistic]

set PPA        [dict get $AC px_per_ang]
lassign [dict get $AC top_window] WIN_W WIN_H
set SIDE_H     [dict get $AC side_window_height]
set MARGIN     [dict get $AC margin]
set BOND_M     [dict get $AC bond_margin]
set OH_RADIUS  [dict get $AC oh_radius]
set HB_RADIUS  [dict get $AC hbond radius]
set HB_DASH    [dict get $AC hbond dash]
set HB_GAP     [dict get $AC hbond gap]

set OH_CUT     [dict get $PA oh_cutoff]
set OH_MOL     [is_true [dict get $PA oh_molecular]]
set HB_CUT     [dict get $PA hbond_cutoff]
set HB_SAME_LAYER [expr {[dict exists $PA hbond_same_layer] && [is_true [dict get $PA hbond_same_layer]]}]
set SIDE_VIEW  [dict get $PA side_view]
set SIDE_DEPTH [dict get $PA side_depth]
set BILAYER    [is_true [dict get $PH bilayer]]

set OUTDIR [file join $FIG1_DIR renders atomistic]
file mkdir $OUTDIR

# ------------------------------------------------------------
# Structure, window centre and replicated patch
# ------------------------------------------------------------

set ST [read_extxyz [file join $FIG1_DIR [dict get $PH structure]]]
set ST [rotate_structure $ST [dict get $PH rotation_deg]]

lassign [oxygen_centroid $ST] CX CY ZC
lassign [dict get $PH centre_offset] DX DY
set CX [expr {$CX + $DX}]
set CY [expr {$CY + $DY}]
# Lower/upper sheet split at the mean O height (bilayers only).
set Z_SPLIT [expr {$BILAYER ? $ZC : 1e9}]

set HX [expr {$WIN_W / 2.0 + $MARGIN + $BOND_M}]
set HY [expr {$WIN_H / 2.0 + $MARGIN + $BOND_M}]
set PATCH [replicate_region $ST [expr {$CX-$HX}] [expr {$CX+$HX}] \
                                [expr {$CY-$HY}] [expr {$CY+$HY}]]
puts "Phase $PHASE: [llength $PATCH] atoms in the patch"

# Name atoms by sheet (O1 lower, O2 upper) and centre on the window.
set ATOMS {}
foreach at $PATCH {
    lassign $at sp p
    lassign $p x y z
    if {$sp eq "O"} {
        set name [expr {$z < $Z_SPLIT ? "O1" : "O2"}]
    } else {
        set name H
    }
    lappend ATOMS [list $name [list [expr {$x-$CX}] [expr {$y-$CY}] [expr {$z-$ZC}]]]
}
}

# ------------------------------------------------------------
# Drawing
# ------------------------------------------------------------

proc set_pretty_display {} {
    display projection Orthographic
    display depthcue off
    display nearclip set 0.01
    display farclip set 100
    display shadows on
    display ambientocclusion on
    display aoambient 0.85
    display aodirect 0.30
    color Display Background white
    axes location Off
    light 0 on
    light 1 on
    light 2 off
    light 3 off
    material change ambient   AOShiny 0.25
    material change diffuse   AOShiny 0.70
    material change specular  AOShiny 0.45
    material change shininess AOShiny 0.55
    # 0 = upper-sheet O (blue), 1 = lower-sheet O (dark red), 10 = H
    color change rgb 0  0.05 0.15 0.95
    color change rgb 1  0.62 0.00 0.00
    color change rgb 10 0.82 0.82 0.82
}

proc add_atom_reps {mol} {
    mol delrep 0 $mol
    foreach {sel col scale} {"name O1" 1 0.9  "name O2" 0 0.9  "name H" 10 0.8} {
        mol representation CPK $scale 0.25 50 50
        mol color ColorID $col
        mol selection $sel
        mol material AOShiny
        mol addrep $mol
    }
}

proc draw_dashed {mol p1 p2 dash gap radius} {
    set d [vsub $p2 $p1]
    set L [vlen $d]
    if {$L < 1e-9} { return }
    set u [vscale [expr {1.0/$L}] $d]
    for {set s 0.0} {$s < $L} {set s [expr {$s + $dash + $gap}]} {
        set e [expr {min($s + $dash, $L)}]
        graphics $mol cylinder [vadd $p1 [vscale $s $u]] [vadd $p1 [vscale $e $u]] \
            radius $radius filled yes resolution 30
    }
}

# Covalent O-H bonds (all pairs below OH_CUT, or strict H2O molecules if
# OH_MOL) and dashed H...O hydrogen bonds to the nearest other O. With
# HB_SAME_LAYER, only acceptors in the same sheet as the donor O count.
proc draw_bonds {mol atoms} {
    global OH_CUT OH_MOL HB_CUT HB_SAME_LAYER OH_RADIUS HB_RADIUS HB_DASH HB_GAP
    set O {}; set Olayer {}; set H {}
    foreach at $atoms {
        lassign $at name p
        if {$name eq "H"} {
            lappend H $p
        } else {
            lappend O $p
            lappend Olayer $name
        }
    }

    set pairs {}
    set ih 0
    foreach h $H {
        set io 0
        foreach o $O {
            set r [dist $o $h]
            if {$r < $OH_CUT} { lappend pairs [list $r $ih $io] }
            incr io
        }
        incr ih
    }
    set pairs [lsort -real -index 0 $pairs]

    graphics $mol color black
    array set owner {}
    array set count {}
    set ncov 0
    foreach pr $pairs {
        lassign $pr r ih io
        if {$OH_MOL} {
            if {[info exists owner($ih)]} { continue }
            if {[info exists count($io)] && $count($io) >= 2} { continue }
        }
        if {![info exists owner($ih)]} { set owner($ih) $io }
        incr count($io)
        graphics $mol cylinder [lindex $O $io] [lindex $H $ih] \
            radius $OH_RADIUS filled yes resolution 40
        incr ncov
    }

    set nhb 0
    if {$HB_CUT > 0} {
        set ih 0
        foreach h $H {
            set best {}
            set bestr $HB_CUT
            set io 0
            set own [expr {[info exists owner($ih)] ? $owner($ih) : -1}]
            foreach o $O layer $Olayer {
                set ok [expr {$io != $own}]
                if {$ok && $HB_SAME_LAYER && $own >= 0} {
                    set ok [expr {$layer eq [lindex $Olayer $own]}]
                }
                if {$ok} {
                    set r [dist $o $h]
                    if {$r < $bestr} { set bestr $r; set best $o }
                }
                incr io
            }
            if {$best ne {}} {
                draw_dashed $mol $h $best $HB_DASH $HB_GAP $HB_RADIUS
                incr nhb
            }
            incr ih
        }
    }
    puts "  $ncov covalent O-H bonds, $nhb hydrogen bonds"
}

# Map centred coordinates to screen coordinates for a view:
# top: (x, y, z); along_y: looking along +y (screen = x, z);
# along_x: looking along -x (screen = y, z).
proc to_view {atoms view} {
    set out {}
    foreach at $atoms {
        lassign $at name p
        lassign $p x y z
        switch -- $view {
            top     { set q [list $x $y $z] }
            along_y { set q [list $x $z [expr {-$y}]] }
            along_x { set q [list $y $z $x] }
            default { error "Unknown view '$view' (top, along_y, along_x)" }
        }
        lappend out [list $name $q]
    }
    # Keep everything behind the screen plane (z <= -1).
    set zmax -1e9
    foreach at $out { set zmax [expr {max($zmax, [lindex $at 1 2])}] }
    set shifted {}
    foreach at $out {
        lassign $at name q
        lassign $q x y z
        lappend shifted [list $name [list $x $y [expr {$z - $zmax - 1.0}]]]
    }
    return $shifted
}

proc render_view {atoms view width_ang height_ang outbase} {
    global PPA OUTDIR PHASE
    set w_px [expr {int(round($width_ang * $PPA))}]
    set h_px [expr {int(round($height_ang * $PPA))}]

    set va [to_view $atoms $view]
    set tmp [file join $OUTDIR "${outbase}_tmp.xyz"]
    write_xyz $tmp $va "$PHASE $view"

    mol new $tmp type xyz autobonds off waitfor all
    set mol [molinfo top]
    set all [atomselect $mol all]
    $all setbonds [lrepeat [$all num] {}]
    $all delete
    foreach {sel rad} {"name O1 O2" 1.52 "name H" 1.0} {
        set s [atomselect $mol $sel]
        $s set radius $rad
        $s delete
    }
    add_atom_reps $mol
    draw_bonds $mol $va

    set_fixed_view $mol $PPA $w_px $h_px
    render_png [file join $OUTDIR "${outbase}.png"]
    write_meta [file join $OUTDIR "${outbase}.json"] [list \
        phase "\"$PHASE\"" view "\"$view\"" px_per_ang $PPA \
        width_ang $width_ang height_ang $height_ang]
    mol delete $mol
    # Only now: VMD may still read the file while building the scene.
    file delete -force $tmp
}

# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

# Atoms of a slab of thickness depth (A) around the window centre, measured
# along the side-view direction. H atoms are kept with their nearest O, so
# no molecule is cut in half.
proc side_slab {atoms view depth} {
    if {$depth <= 0} { return $atoms }
    set k [expr {$view eq "along_y" ? 1 : 0}]
    set O {}; set keepO {}
    foreach at $atoms {
        lassign $at name p
        if {$name ne "H"} {
            lappend O $p
            lappend keepO [expr {abs([lindex $p $k]) <= 0.5*$depth}]
        }
    }
    set out {}
    foreach at $atoms {
        lassign $at name p
        if {$name ne "H"} {
            if {abs([lindex $p $k]) <= 0.5*$depth} { lappend out $at }
            continue
        }
        set best 1e9; set keep 0
        foreach o $O ko $keepO {
            set r [dist $o $p]
            if {$r < $best} { set best $r; set keep $ko }
        }
        if {$keep} { lappend out $at }
    }
    return $out
}

proc main {} {
    global PHASE WIN_W WIN_H MARGIN SIDE_H SIDE_VIEW SIDE_DEPTH ATOMS
    setup
    set_pretty_display

    set w_reg [expr {$WIN_W + 2.0*$MARGIN}]
    set h_reg [expr {$WIN_H + 2.0*$MARGIN}]

    puts "Top view ($w_reg x $h_reg A)"
    render_view $ATOMS top $w_reg $h_reg "${PHASE}_top"

    puts "Side view $SIDE_VIEW ($w_reg x $SIDE_H A)"
    render_view [side_slab $ATOMS $SIDE_VIEW $SIDE_DEPTH] $SIDE_VIEW \
        $w_reg $SIDE_H "${PHASE}_side"
}

if {[catch main err]} {
    puts "ERROR: $err"
    puts $::errorInfo
    exit 1
}
puts FINISHED
exit
