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
    ttranslate relief_cutter 5.2 3.8 2.7
    bcut relief_cut relief_raised relief_cutter
    unifysamedom relief_solid relief_cut
    export_fixture synthetic_relief relief_solid
}

# Independently dimensioned asymmetric bevels with a constant middle section.
# The separate ruled sides and cap planes should reconstruct one four-station loft.
proc rectangle {name x y z} {
    uplevel 1 [list polyline $name [expr {-$x}] [expr {-$y}] $z $x [expr {-$y}] $z $x $y $z [expr {-$x}] $y $z [expr {-$x}] [expr {-$y}] $z]
}

proc beveled_bar {} {
    rectangle bar0 1.5 0.8 0
    rectangle bar1 2.0 1.2 0.75
    rectangle bar2 2.0 1.2 6.5
    rectangle bar3 1.3 0.7 7.5
    thrusections bar 1 1 bar0 bar1 bar2 bar3
    export_fixture synthetic_beveled_bar bar
}

# Two tangent elbows and three straight legs, with either a full circular
# profile or two independently trimmed half-circles. The latter is exported
# obliquely to exercise chart partitioning without Cartesian-axis assumptions.
proc round_sweep {name split} {
    set angle_pi [expr {acos(-1)}]
    polyline leg0 0 0 0 3 0 0
    circle a0 3 2 0 0 0 1 1 0 0 2
    mkedge elbow0 a0 [expr {-$angle_pi/2}] 0
    polyline leg1 5 2 0 5 5 0
    circle a1 7 5 0 0 0 1 1 0 0 2
    mkedge elbow1 a1 [expr {$angle_pi/2}] $angle_pi
    polyline leg2 7 7 0 10 7 0
    wire spine leg0 elbow0 leg1 elbow1 leg2
    set radius [expr {$split ? 0.55 : 0.4}]
    circle profile_circle 0 0 0 1 0 0 0 1 0 $radius
    if {$split} {
        mkedge profile_a profile_circle 0 $angle_pi
        mkedge profile_b profile_circle $angle_pi [expr {2*$angle_pi}]
        wire profile_wire profile_a profile_b
    } else {
        mkedge profile_edge profile_circle
        wire profile_wire profile_edge
    }
    mkplane profile_face profile_wire
    pipe swept spine profile_face
    if {$split} {
        trotate swept 0 0 0 1 2 3 37
    }
    export_fixture $name swept
}

# An asymmetric polygon with both convex and concave corners. The lack of
# rotational symmetry also makes exact quarter-turn instancing unambiguous.
proc asymmetric_prism {} {
    polyline polygon_wire 0 0 0 7 0 0 7 1.5 0 6 1.5 0 6 2.8 0 7.5 2.8 0 7.5 5.3 0 5.8 6.1 0 4.5 6.1 0 4.5 4.6 0 3.2 4.6 0 3.2 7.0 0 1.0 7.0 0 0 5.5 0 0 3.2 0 1.4 3.2 0 1.4 1.6 0 0 1.6 0 0 0 0
    mkplane polygon_face polygon_wire
    prism polygon polygon_face 0 0 2.4
    export_fixture synthetic_asymmetric_prism polygon
}

# Nine-edge profile with three distinct arc radii and a reentrant corner.
proc curved_prism {} {
    set angle_pi [expr {acos(-1)}]
    polyline edge0 0 0 0 6 0 0
    circle c0 6 1 0 0 0 1 1 0 0 1
    mkedge edge1 c0 [expr {-$angle_pi/2}] 0
    polyline edge2 7 1 0 7 4 0
    circle c1 6.3 4 0 0 0 1 1 0 0 0.7
    mkedge edge3 c1 0 [expr {$angle_pi/2}]
    polyline edge4 6.3 4.7 0 2 4.7 0
    circle c2 2 4.2 0 0 0 1 1 0 0 0.5
    mkedge edge5 c2 [expr {$angle_pi/2}] $angle_pi
    polyline tail 1.5 4.2 0 1.5 2 0 0 2 0 0 0 0
    wire profile edge0 edge1 edge2 edge3 edge4 edge5 tail
    mkplane face profile
    prism curved face 0 0 1.7
    export_fixture synthetic_curved_prism curved
}

# Three unequal blind circular cuts and one raised disk. Non-integral
# translation exercises physical placement of the shallow revolution caps.
proc circular_reliefs {name translated} {
    box host 0 0 0 12 8 3
    foreach {x y radius depth} {2 2 0.25 0.05 5 5 0.85 0.2 9 2.5 1.15 0.35} {
        pcylinder cutter $radius [expr {$depth + 0.3}]
        ttranslate cutter $x $y [expr {3.0 - $depth}]
        bcut host host cutter
    }
    pcylinder disk 0.6 0.35
    ttranslate disk 9 6 2.9
    bfuse host host disk
    unifysamedom body host
    if {$translated} {
        ttranslate body -17.3 5.7 2.125
    }
    export_fixture $name body
}

# Slender pins exercise the small cross-section / long axial interval
# regime separately from the larger beveled bar. Reverse the axial direction
# far from the origin, and include a one-sided three-station taper.
proc beveled_pins {} {
    rectangle pin0 0.075 0.075 0
    rectangle pin1 0.19 0.19 0.27
    rectangle pin2 0.19 0.19 8.6
    rectangle pin3 0.075 0.075 9.02
    thrusections pin 1 1 pin0 pin1 pin2 pin3
    export_fixture synthetic_slender_pin pin
    ttranslate pin 413.27 -281.13 5.2
    trotate pin 413.27 -281.13 5.2 1 0 0 180
    export_fixture synthetic_remote_pin pin

    rectangle tip0 0.32 0.32 0
    rectangle tip1 0.32 0.32 3.2
    rectangle tip2 0.085 0.085 3.51
    thrusections single 1 1 tip0 tip1 tip2
    trotate single 0 0 0 1 0 0 90
    ttranslate single -2.35 6.27 1.18
    export_fixture synthetic_one_end_pin single
}

# Independently authored five-slab solid with offset, unequal station
# footprints. The recess provides a two-station nested-loop case.
proc sectional_solids {} {
    box body 0 0 0 5 4 0.6
    foreach {x y z w d h} {0.6 -0.3 0.6 3.8 4.1 0.8 0.2 0.8 1.4 4.7 2.7 0.7 1.2 0.5 2.1 2.6 3.2 1.2 1.8 1.4 3.3 1.7 1.3 0.9} {
        box next $x $y $z $w $d $h
        bfuse body body next
    }
    unifysamedom body body
    export_fixture synthetic_sectional_five body

    box body 0 0 0 8 6 2
    box cutter 1 1 0.8 4 1.5 2
    box cutter2 3.5 1 0.8 1.5 3.5 2
    bfuse tool cutter cutter2
    bcut body body tool
    unifysamedom body body
    export_fixture synthetic_sectional_recess body
}

# Capsule-shaped sections retain actual circular side carriers.
proc capsule {name x y r len z h} {
    uplevel 1 [list box $name $x [expr {$y-$r}] $z $len [expr {2*$r}] $h]
    foreach cx [list $x [expr {$x+$len}]] {
        uplevel 1 [list pcylinder disc $r $h]
        uplevel 1 [list ttranslate disc $cx $y $z]
        uplevel 1 [list bfuse $name $name disc]
    }
}

proc rounded_sectional_solids {} {
    capsule body 0 0 1.5 4 0 0.9
    capsule top 0.4 0.25 0.8 3.2 0.9 1.4
    bfuse body body top
    unifysamedom body body
    export_fixture synthetic_sectional_capsules body
    pcylinder tool 0.3 2
    ttranslate tool 2.4 0.25 1.8
    bcut body body tool
    unifysamedom body body
    export_fixture synthetic_sectional_capsules_blind body
}

if {[catch {
    rational_prism
    relief
    beveled_bar
    round_sweep synthetic_round_sweep 0
    round_sweep synthetic_split_round_sweep 1
    asymmetric_prism
    curved_prism
    circular_reliefs synthetic_circular_reliefs 0
    circular_reliefs synthetic_translated_circular_reliefs 1
    beveled_pins
    sectional_solids
    rounded_sectional_solids
} reason]} {
    puts stderr "Synthetic fixture generation failed: $reason"
    exit 1
}
exit 0
