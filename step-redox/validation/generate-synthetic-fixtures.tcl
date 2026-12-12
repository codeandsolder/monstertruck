# Original small CAD specimens, generated independently of the recognition
# code with OCCT DRAW. Run in an empty output directory:
# DRAWEXE -b -f /path/to/validation/generate-synthetic-fixtures.tcl
pload MODELING
pload XDE

proc export_fixture {name shape} {
    uplevel 1 [list checkshape $shape]
    set output "${name}.step"
    set temporary "${output}.tmp"
    newmodel
    uplevel 1 [list stepwrite a $shape $temporary]
    if {![file exists $temporary] || [file size $temporary] == 0} {
        error "OCCT failed to export $name"
    }
    set fp [open $temporary rb]
    set text [read $fp]
    close $fp
    # Only the volatile FILE_NAME header is normalized. Preserve every
    # authored geometric entity, trim and topological reference.
    if {![regsub {FILE_NAME\([^;]*\);} $text "FILE_NAME('$name','2000-01-01T00:00:00',('codeandsolder'),('codeandsolder'),'OCCT','OCCT','');" text]} {
        error "missing STEP header in $name"
    }
    regsub -all -line {[ \t]+$} $text "" text
    set fp [open $temporary wb]
    puts -nonewline $fp $text
    close $fp
    file rename -force $temporary $output
}

proc rational_prism {} {
    # Exact rational quarter-circle arc; the top profile remains planar.
    set weight [expr {sqrt(0.5)}]
    polyline r0 0 0 0 4 0 0 4 2 0
    bsplinecurve rounded 2 2 0 3 1 3 4 2 0 1 4 3 0 $weight 3 3 0 1
    mkedge r1 rounded
    polyline r2 3 3 0 0 3 0 0 0 0
    wire rational_wire r0 r1 r2
    mkplane rational_face rational_wire
    prism rational_solid rational_face 0 0 2
    export_fixture synthetic_rational_prism rational_solid
    # Give the side's generating rational curve a different exact knot
    # basis from its cap edges. Insert a double knot at t=1/2 by homogeneous
    # de Casteljau subdivision of the original three homogeneous controls.
    # This retains the complete geometric curve AND its parameterization.
    set path synthetic_rational_prism.step
    set fp [open $path rb]
    set text [read $fp]
    close $fp
    if {![regexp {SURFACE_OF_LINEAR_EXTRUSION\('',#([0-9]+),#[0-9]+\);} $text -> curve]} {
        error "missing rational swept side"
    }
    set maximum 0
    foreach {match id} [regexp -all -inline -line {^#([0-9]+) =} $text] {
        set maximum [expr {max($maximum, $id)}]
    }
    set ids {}
    set points ""
    set middle [expr {(1.0 + $weight) / 2.0}]
    set low [expr {(2.0 + 3.0 * $weight) / (1.0 + $weight)}]
    set midx [expr {(7.0 + 8.0 * $weight) / (2.0 + 2.0 * $weight)}]
    set midy [expr {(5.0 + 6.0 * $weight) / (2.0 + 2.0 * $weight)}]
    set high [expr {(3.0 + 4.0 * $weight) / (1.0 + $weight)}]
    foreach xy [list {4 2} [list 4 $low] [list $midx $midy] [list $high 3] {3 3}] {
        lassign $xy x y
        incr maximum
        lappend ids "#$maximum"
        append points "#$maximum = CARTESIAN_POINT('',([format %.17E $x],[format %.17E $y],0.));\n"
    }
    set refined "#$curve = ( BOUNDED_CURVE() B_SPLINE_CURVE(2,([join $ids ,]),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,2,3),(0.,0.5,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,$middle,$middle,$middle,1.)) REPRESENTATION_ITEM('') );"
    if {![regsub "#$curve = \[^;\]*;" $text $refined text]} {
        error "missing source rational curve"
    }
    set end [string last "ENDSEC;" $text]
    set text "[string range $text 0 [expr {$end - 1}]]$points[string range $text $end end]"
    set fp [open $path wb]
    puts -nonewline $fp $text
    close $fp
}

proc relief {} {
    # Raised rectangular island and translated circular blind recess on an
    # otherwise plain host; each tool crosses the original top face.
    box relief_host 0 0 0 8 6 3
    box relief_island 1 1 2.8 2 1.5 0.4
    bfuse relief_raised relief_host relief_island
    pcylinder relief_cutter 0.7 0.5
    translate relief_cutter 5.2 3.8 2.7
    bcut relief_cut relief_raised relief_cutter
    unifysamedom relief_solid relief_cut
    export_fixture synthetic_relief relief_solid
}

if {[catch {
    rational_prism
    relief
} reason]} {
    puts stderr "Synthetic fixture generation failed: $reason"
    exit 1
}
exit 0
