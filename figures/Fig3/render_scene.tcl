# Render one scene written by make_scenes.py (renders/<tag>.xyz + <tag>_draw.tcl)
# to renders/<tag>.tga with external Tachyon (ambient occlusion, shadows).
#
# Run from this folder via render_all.sh:
#   vmd -dispdev text -eofexit < render_scene.tcl
# env: TAG, VIEW_SCALE (fixed scale -> identical A/px for all scenes), WIN_W, WIN_H,
#      O1_RGB / O2_RGB (lower / upper O layer), LATTICE_RGB, LATTICE1_RGB,
#      LATTICE_RADIUS, TACHYON_BIN (optional)

proc env_or {name default} {
    global env
    if {[info exists env($name)]} { return $env($name) }
    return $default
}

proc find_tachyon {} {
    global env
    set t [env_or TACHYON_BIN ""]
    if {$t ne ""} { return $t }
    foreach dir [list [env_or VMDDIR ""] [file dirname [info nameofexecutable]]] {
        if {$dir eq ""} { continue }
        set hits [glob -nocomplain -directory $dir tachyon_*]
        if {[llength $hits]} { return [lindex $hits 0] }
    }
    error "Tachyon not found; set TACHYON_BIN=/path/to/tachyon"
}

proc main {} {
    global env BOND_RADIUS LATTICE_RADIUS LATTICE_COLOR_O1 LATTICE_COLOR_O2 LATTICE_MATERIAL
    set TAG $env(TAG)
    set S   $env(VIEW_SCALE)
    set BOND_RADIUS 0.07
    set LATTICE_RADIUS [env_or LATTICE_RADIUS 0.05]
    set LATTICE_COLOR_O1 10
    set LATTICE_COLOR_O2 9
    set LATTICE_MATERIAL AOShiny
    set RENDER_UPSCALE 2
    set AA_SAMPLES 4
    set AO_SAMPLES 8

    color change rgb 2 0.38 0.38 0.38
    color change rgb 7 0.18 0.78 0.42
    color change rgb 6 0.88 0.88 0.88
    color change rgb 8 1.00 1.00 1.00
    color change rgb 1 {*}$env(O2_RGB)
    color change rgb 3 {*}$env(O1_RGB)
    color change rgb 9 {*}$env(LATTICE_RGB)
    color change rgb 10 {*}[env_or LATTICE1_RGB $env(LATTICE_RGB)]

    display projection Orthographic
    color Display Background white
    axes location Off
    display depthcue off
    display shadows on
    display ambientocclusion on
    display aoambient 0.8
    display aodirect 0.2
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

    mol new renders/${TAG}.xyz type xyz autobonds off waitfor all
    set mol [molinfo top]
    set all [atomselect $mol all]
    $all setbonds [lrepeat [$all num] {}]
    $all delete
    mol delrep 0 $mol
    set HR [env_or H_RADIUS 0.44]
    foreach {sel rad col} [list "name C" 0.42 2  "name F" 0.55 7  "name O2" 0.72 1  "name O1" 0.72 3  "name H" $HR 8] {
        mol representation CPK $rad 0.30 100 100
        mol color ColorID $col
        mol selection $sel
        mol material AOShiny
        mol addrep $mol
    }
    source renders/${TAG}_draw.tcl
    draw_scene

    display resize $env(WIN_W) $env(WIN_H)
    display update
    set I {{1 0 0 0} {0 1 0 0} {0 0 1 0} {0 0 0 1}}
    molinfo $mol set center_matrix [list $I]
    molinfo $mol set rotate_matrix [list $I]
    molinfo $mol set global_matrix [list $I]
    molinfo $mol set scale_matrix  [list [list [list $S 0 0 0] [list 0 $S 0 0] [list 0 0 $S 0] {0 0 0 1}]]

    display update
    foreach {w h} [display get size] break
    set W [expr {int($w * $RENDER_UPSCALE)}]
    set H [expr {int($h * $RENDER_UPSCALE)}]
    catch {display aosamples $AO_SAMPLES}
    render Tachyon renders/${TAG}.dat
    exec [find_tachyon] -aasamples $AA_SAMPLES -res $W $H renders/${TAG}.dat \
        -format TARGA -o renders/${TAG}.tga
    file delete -force renders/${TAG}.dat
    puts "rendered renders/${TAG}.tga ${W}x${H}"
}

if {[catch main err]} {
    puts "ERROR: $err"
} else {
    puts FINISHED
}
exit
