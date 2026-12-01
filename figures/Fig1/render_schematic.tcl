# ============================================================
# render_schematic.tcl -- schematic oxygen network of one phase
#
# Usage (from figures/Fig1):
#   vmd -dispdev text -eofexit -args <phase> < render_schematic.tcl
#
# The script is fed on stdin (standard VMD batch idiom). With -e instead,
# VMD quits as soon as stdin reaches end-of-file, which can cut the script
# short and leave blank images when it is not run from a terminal.
#
# <phase> is a "name" from fig1_config.json.
#
# Output (renders/schematic/):
#   <phase>.png   (zoom * top_window) Angstrom, same centre and orientation
#                 as the atomistic top view
#   <phase>.json  scale and extent
#
# Vertices are oxygen atoms, edges are drawn between two oxygens when
#   mode "oo":     their in-plane distance is below oo_xy_cutoff and their
#                  height difference below oo_z_cutoff, or
#   mode "bridge": a single H lies within bridge_cutoff of both
#                  (an O-H-O bridge); with "same_layer_only": true only
#                  bridges within one sheet are drawn.
# Lower-sheet oxygens and bonds use the first colour, upper-sheet ones the
# second; bonds between the sheets are split half/half.
# ============================================================

# Run from figures/Fig1 (the script arrives on stdin, so [info script] is empty).
source vmd_common.tcl

# VMD echoes the result of every top-level command of a -e script, so all
# work happens inside procs.

proc layer_color_id {layer} {
    return [expr {$layer == 1 ? 30 : 31}]
}

proc draw_edge {mol ri li rj lj radius} {
    if {$li == $lj} {
        graphics $mol color [layer_color_id $li]
        graphics $mol cylinder $ri $rj radius $radius resolution 32
    } else {
        set rm [vscale 0.5 [vadd $ri $rj]]
        graphics $mol color [layer_color_id $li]
        graphics $mol cylinder $ri $rm radius $radius resolution 32
        graphics $mol color [layer_color_id $lj]
        graphics $mol cylinder $rm $rj radius $radius resolution 32
    }
}

# Edges between replicated oxygens, as index pairs into the O list.
proc find_edges {sc Opos Olayer Hpos} {
    set mode [dict get $sc mode]
    set nO [llength $Opos]
    set edges {}

    if {$mode eq "oo"} {
        set xycut [dict get $sc oo_xy_cutoff]
        set zcut  [dict get $sc oo_z_cutoff]
        for {set i 0} {$i < $nO} {incr i} {
            lassign [lindex $Opos $i] xi yi zi
            for {set j [expr {$i+1}]} {$j < $nO} {incr j} {
                lassign [lindex $Opos $j] xj yj zj
                set dx [expr {$xj-$xi}]
                set dy [expr {$yj-$yi}]
                if {abs($dx) > $xycut || abs($dy) > $xycut} { continue }
                if {sqrt($dx*$dx + $dy*$dy) < $xycut && abs($zj-$zi) < $zcut} {
                    lappend edges [list $i $j]
                }
            }
        }
    } elseif {$mode eq "bridge"} {
        set cut [dict get $sc bridge_cutoff]
        set same_only [expr {[dict exists $sc same_layer_only] && [is_true [dict get $sc same_layer_only]]}]
        array set seen {}
        foreach h $Hpos {
            lassign $h xh yh
            set cands {}
            for {set i 0} {$i < $nO} {incr i} {
                lassign [lindex $Opos $i] xo yo
                if {abs($xo-$xh) > $cut || abs($yo-$yh) > $cut} { continue }
                set d [dist [lindex $Opos $i] $h]
                if {$d < $cut} { lappend cands [list $d $i] }
            }
            if {[llength $cands] < 2} { continue }
            set cands [lsort -real -index 0 $cands]
            set i [lindex $cands 0 1]
            set j [lindex $cands 1 1]
            if {$same_only && [lindex $Olayer $i] != [lindex $Olayer $j]} { continue }
            set key [expr {min($i,$j)}],[expr {max($i,$j)}]
            if {![info exists seen($key)]} {
                set seen($key) 1
                lappend edges [list $i $j]
            }
        }
    } else {
        error "Unknown schematic mode '$mode' (oo, bridge)"
    }
    return $edges
}

proc main {} {
    global argv FIG1_DIR

    if {[llength $argv] < 1} {
        puts "Usage (from figures/Fig1): vmd -dispdev text -eofexit -args <phase> < render_schematic.tcl"
        exit 1
    }
    set phase [lindex $argv 0]

    set cfg [load_config]
    set ph  [get_phase $cfg $phase]
    set sc  [dict get $ph schematic]
    set gs  [dict get $cfg schematic]
    lassign [dict get $cfg atomistic top_window] win_w win_h

    set ppa    [dict get $gs px_per_ang]
    set bond_r [dict get $gs bond_radius]
    set joint_r [dict get $gs joint_radius]
    set zoom   [dict get $sc zoom]
    set bilayer [is_true [dict get $ph bilayer]]

    set outdir [file join $FIG1_DIR renders schematic]
    file mkdir $outdir

    # Structure, centre and replicated patch (as in render_atomistic.tcl)
    set st [read_extxyz [file join $FIG1_DIR [dict get $ph structure]]]
    set st [rotate_structure $st [dict get $ph rotation_deg]]
    lassign [oxygen_centroid $st] cx cy zc
    lassign [dict get $ph centre_offset] dx dy
    set cx [expr {$cx + $dx}]
    set cy [expr {$cy + $dy}]
    set z_split [expr {$bilayer ? $zc : 1e9}]

    set w_reg [expr {$zoom * $win_w}]
    set h_reg [expr {$zoom * $win_h}]
    set pad 3.0
    set hx [expr {$w_reg/2.0 + $pad}]
    set hy [expr {$h_reg/2.0 + $pad}]
    set patch [replicate_region $st [expr {$cx-$hx}] [expr {$cx+$hx}] \
                                    [expr {$cy-$hy}] [expr {$cy+$hy}]]

    set Opos {}; set Olayer {}; set Hpos {}
    foreach at $patch {
        lassign $at sp p
        lassign $p x y z
        set q [list [expr {$x-$cx}] [expr {$y-$cy}] [expr {$z-$zc-3.0}]]
        if {$sp eq "O"} {
            lappend Opos $q
            lappend Olayer [expr {$z < $z_split ? 1 : 2}]
        } else {
            lappend Hpos $q
        }
    }

    set edges [find_edges $sc $Opos $Olayer $Hpos]
    puts "Phase $phase: [llength $Opos] O, [llength $edges] edges"

    # Display
    display projection Orthographic
    display depthcue off
    display nearclip set 0.01
    display farclip set 100
    display shadows off
    display ambientocclusion on
    display aoambient 0.8
    display aodirect 0.3
    color Display Background white
    axes location Off
    lassign [dict get $sc colors] c1 c2
    color change rgb 30 {*}$c1
    color change rgb 31 {*}$c2

    mol new
    set mol [molinfo top]
    foreach e $edges {
        lassign $e i j
        draw_edge $mol [lindex $Opos $i] [lindex $Olayer $i] \
                       [lindex $Opos $j] [lindex $Olayer $j] $bond_r
    }
    foreach r $Opos l $Olayer {
        graphics $mol color [layer_color_id $l]
        graphics $mol sphere $r radius $joint_r resolution 32
    }

    set w_px [expr {int(round($w_reg * $ppa))}]
    set h_px [expr {int(round($h_reg * $ppa))}]
    set_fixed_view $mol $ppa $w_px $h_px
    render_png [file join $outdir "${phase}.png"]
    write_meta [file join $outdir "${phase}.json"] [list \
        phase "\"$phase\"" view "\"schematic\"" px_per_ang $ppa \
        width_ang $w_reg height_ang $h_reg]
}

if {[catch main err]} {
    puts "ERROR: $err"
    puts $::errorInfo
    exit 1
}
puts FINISHED
exit
