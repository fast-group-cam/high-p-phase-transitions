# ============================================================
# vmd_common.tcl -- helpers shared by render_atomistic.tcl and
# render_schematic.tcl (sourced, not run directly).
#
# Structures are read from extended-XYZ files, rotated in the xy-plane,
# replicated over a rectangular window and drawn in a coordinate frame in
# which screen-x = x, screen-y = y and the camera looks along -z. The view
# matrices are set explicitly, so every image has a known, fixed scale
# (px_per_ang) and the window centre lies exactly at the image centre.
# ============================================================

package require json

set FIG1_DIR [file normalize [file dirname [info script]]]

# ------------------------------------------------------------
# Configuration
# ------------------------------------------------------------

proc load_config {} {
    global FIG1_DIR
    set f [open [file join $FIG1_DIR fig1_config.json] r]
    fconfigure $f -encoding utf-8
    set cfg [::json::json2dict [read $f]]
    close $f
    return $cfg
}

proc get_phase {cfg name} {
    foreach ph [dict get $cfg phases] {
        if {[dict get $ph name] eq $name} { return $ph }
    }
    set names {}
    foreach ph [dict get $cfg phases] { lappend names [dict get $ph name] }
    error "Unknown phase '$name'. Available: $names"
}

proc phase_names {cfg} {
    set names {}
    foreach ph [dict get $cfg phases] { lappend names [dict get $ph name] }
    return $names
}

proc is_true {v} {
    return [expr {$v eq "true" || $v eq "1"}]
}

# ------------------------------------------------------------
# Small vector helpers (3-vectors as Tcl lists)
# ------------------------------------------------------------

proc vadd {a b} {
    lassign $a ax ay az; lassign $b bx by bz
    return [list [expr {$ax+$bx}] [expr {$ay+$by}] [expr {$az+$bz}]]
}
proc vsub {a b} {
    lassign $a ax ay az; lassign $b bx by bz
    return [list [expr {$ax-$bx}] [expr {$ay-$by}] [expr {$az-$bz}]]
}
proc vscale {s a} {
    lassign $a ax ay az
    return [list [expr {$s*$ax}] [expr {$s*$ay}] [expr {$s*$az}]]
}
proc vlen {a} {
    lassign $a ax ay az
    return [expr {sqrt($ax*$ax + $ay*$ay + $az*$az)}]
}
proc dist {a b} { return [vlen [vsub $a $b]] }

# ------------------------------------------------------------
# Structure input
# ------------------------------------------------------------

# Returns a dict with keys: a b c (lattice vectors), species, pos
proc read_extxyz {path} {
    set f [open $path r]
    gets $f nline
    gets $f comment
    set natoms [expr {[string trim $nline] + 0}]
    if {![regexp {Lattice="([^"]+)"} $comment -> latt]} {
        error "No Lattice=\"...\" in comment line of $path"
    }
    set v [regexp -all -inline {\S+} $latt]
    set species {}
    set pos {}
    for {set i 0} {$i < $natoms} {incr i} {
        gets $f line
        set p [regexp -all -inline {\S+} $line]
        lappend species [lindex $p 0]
        lappend pos [list [lindex $p 1] [lindex $p 2] [lindex $p 3]]
    }
    close $f
    return [dict create \
        a [lrange $v 0 2] b [lrange $v 3 5] c [lrange $v 6 8] \
        species $species pos $pos]
}

# Rotate positions and in-plane lattice vectors about the z-axis.
proc rotate_structure {st deg} {
    set t [expr {$deg * acos(-1.0) / 180.0}]
    set c [expr {cos($t)}]
    set s [expr {sin($t)}]
    set rot {}
    foreach r [dict get $st pos] {
        lassign $r x y z
        lappend rot [list [expr {$c*$x - $s*$y}] [expr {$s*$x + $c*$y}] $z]
    }
    dict set st pos $rot
    foreach k {a b} {
        lassign [dict get $st $k] x y z
        dict set st $k [list [expr {$c*$x - $s*$y}] [expr {$s*$x + $c*$y}] $z]
    }
    return $st
}

# Centroid of the O atoms of the unit cell, and their mean z.
proc oxygen_centroid {st} {
    set sx 0.0; set sy 0.0; set sz 0.0; set n 0
    foreach sp [dict get $st species] r [dict get $st pos] {
        if {$sp ne "O"} { continue }
        lassign $r x y z
        set sx [expr {$sx+$x}]; set sy [expr {$sy+$y}]; set sz [expr {$sz+$z}]
        incr n
    }
    return [list [expr {$sx/$n}] [expr {$sy/$n}] [expr {$sz/$n}]]
}

# Range of lattice translations (n, m) needed to cover the rectangle
# [x0,x1] x [y0,y1] with images of the unit cell.
proc translation_range {st x0 x1 y0 y1} {
    lassign [dict get $st a] ax ay
    lassign [dict get $st b] bx by
    set det [expr {$ax*$by - $ay*$bx}]
    set nmin 1e9; set nmax -1e9; set mmin 1e9; set mmax -1e9
    foreach x [list $x0 $x1] {
        foreach y [list $y0 $y1] {
            set n [expr {( $by*$x - $bx*$y) / $det}]
            set m [expr {(-$ay*$x + $ax*$y) / $det}]
            set nmin [expr {min($nmin, $n)}]; set nmax [expr {max($nmax, $n)}]
            set mmin [expr {min($mmin, $m)}]; set mmax [expr {max($mmax, $m)}]
        }
    }
    # +-2 cells: atoms are not necessarily wrapped into the unit cell
    return [list [expr {int(floor($nmin)) - 2}] [expr {int(ceil($nmax)) + 2}] \
                 [expr {int(floor($mmin)) - 2}] [expr {int(ceil($mmax)) + 2}]]
}

# All periodic images of the atoms that fall inside [x0,x1] x [y0,y1].
# Returns a list of {species {x y z}}.
proc replicate_region {st x0 x1 y0 y1} {
    lassign [translation_range $st $x0 $x1 $y0 $y1] n0 n1 m0 m1
    set a [dict get $st a]
    set b [dict get $st b]
    set atoms {}
    for {set n $n0} {$n <= $n1} {incr n} {
        for {set m $m0} {$m <= $m1} {incr m} {
            set shift [vadd [vscale $n $a] [vscale $m $b]]
            foreach sp [dict get $st species] r [dict get $st pos] {
                set p [vadd $r $shift]
                lassign $p x y
                if {$x >= $x0 && $x <= $x1 && $y >= $y0 && $y <= $y1} {
                    lappend atoms [list $sp $p]
                }
            }
        }
    }
    return $atoms
}

# ------------------------------------------------------------
# Rendering
# ------------------------------------------------------------

# Fix the view so that drawing coordinate (0,0) is the image centre and one
# Angstrom spans px_per_ang pixels. In orthographic mode the image height
# covers (display height / 2) world units.
proc set_fixed_view {mol px_per_ang width_px height_px} {
    display resize $width_px $height_px
    set world_h [expr {[display get height] / 2.0}]
    set s [expr {$px_per_ang * $world_h / double($height_px)}]
    set I {{1 0 0 0} {0 1 0 0} {0 0 1 0} {0 0 0 1}}
    molinfo $mol set center_matrix [list $I]
    molinfo $mol set rotate_matrix [list $I]
    molinfo $mol set global_matrix [list $I]
    molinfo $mol set scale_matrix [list [list \
        [list $s 0 0 0] [list 0 $s 0 0] [list 0 0 $s 0] {0 0 0 1}]]
}

# Render with Tachyon and convert the TGA with ImageMagick to
#   <base>.png  and  <base>.pdf  (same pixels, lossless Zip compression;
#   600 dpi only sets the nominal page size of the PDF).
proc render_png {outfile} {
    set base [file rootname $outfile]
    set tga "${base}.tga"
    display update
    render TachyonInternal $tga
    set im ""
    foreach cmd {magick convert} {
        if {![catch {exec $cmd -version}]} { set im $cmd; break }
    }
    if {$im eq ""} {
        error "ImageMagick (magick or convert) is needed to convert $tga."
    }
    exec $im $tga "${base}.png"
    exec $im $tga -units PixelsPerInch -density 600 -compress Zip "${base}.pdf"
    file delete -force $tga
    puts "Wrote ${base}.png and ${base}.pdf"
}

# Small JSON side-car with the geometry of a render.
proc write_meta {path pairs} {
    set f [open $path w]
    set items {}
    foreach {k v} $pairs {
        lappend items [format {  "%s": %s} $k $v]
    }
    puts $f "\{\n[join $items ",\n"]\n\}"
    close $f
}

# Write atoms ({name {x y z}} list) as plain XYZ for VMD.
proc write_xyz {path atoms comment} {
    set f [open $path w]
    puts $f [llength $atoms]
    puts $f $comment
    foreach at $atoms {
        lassign $at name p
        lassign $p x y z
        puts $f [format "%-3s %14.8f %14.8f %14.8f" $name $x $y $z]
    }
    close $f
}
