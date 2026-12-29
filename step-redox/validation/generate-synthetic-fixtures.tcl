# Original small CAD specimens, generated independently of the recognition
# code with OCCT DRAW. Run in an empty output directory:
# DRAWEXE -b -f /path/to/validation/generate-synthetic-fixtures.tcl
pload MODELING
pload XDE
source [file join [file dirname [info script]] generate-authored-healing-fixtures.tcl]
source [file join [file dirname [info script]] generate-lanced-tab.tcl]

proc export_fixture {name shape {expected_solids 1}} {
    set validity [uplevel 1 [list checkshape $shape]]
    if {![string match "*This shape seems to be valid*" $validity]} {
        error "invalid authored fixture $name: $validity"
    }
    set counts [uplevel 1 [list nbshapes $shape]]
    if {![regexp {\n SOLID[ \t]*:[ \t]*([0-9]+)[ \t]*\n} $counts -> solids] ||
        $solids != $expected_solids} {
        error "unexpected solid count in $name"
    }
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
    planar_station_solid bar [rectangular_stations {{1.5 .8 0} {2.0 1.2 .75} {2.0 1.2 6.5} {1.3 .7 7.5}}]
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

# Choose edges by authored geometric position, not transient DRAW numbering.
proc edge_group {shape group mode z expected} {
    set selected {}
    foreach edge [uplevel 1 [list explode $shape E]] {
        uplevel 1 [list bounding $edge -optimal -noTriangulation -save xmin ymin zmin xmax ymax zmax]
        set z0 [uplevel 1 {dval zmin}]
        set z1 [uplevel 1 {dval zmax}]
        if {($mode eq "vertical" && $z1-$z0 > 0.1) ||
            ($mode eq "plane" && abs($z0-$z)<1e-6 && abs($z1-$z)<1e-6)} {
            lappend selected $edge
        }
    }
    if {[llength $selected] != $expected} {error "unexpected $mode edge count"}
    uplevel 1 [list compound {*}$selected $group]
}

# Three disjoint coupled perimeters over two earlier sets of vertical rounds.
# Distinct radii exercise the dependency between inverse treatment layers.
proc coupled_rounds {} {
    box base 10 8 2
    edge_group base verticals vertical 0 4
    fillet inner base 0.9 verticals
    box tower 2 2 2 5 3.5 2.5
    edge_group tower tower_verticals vertical 0 4
    fillet upper tower 0.65 tower_verticals
    bfuse host inner upper
    unifysamedom host host
    edge_group host bottom_edges plane 0 8
    edge_group host top_edges plane 4.5 8
    set shoulder {}
    foreach edge [explode host E] {
        bounding $edge -optimal -noTriangulation -save xmin ymin zmin xmax ymax zmax
        if {abs([dval zmin]-2)<1e-6 && abs([dval zmax]-2)<1e-6 &&
            ([dval xmin]<1 || [dval ymin]<1 || [dval xmax]>9 || [dval ymax]>7)} {
            lappend shoulder $edge
        }
    }
    if {[llength $shoulder] != 8} {error "expected eight outer shoulder edges"}
    compound {*}$shoulder shoulder_edges
    fillet outer host 0.22 bottom_edges 0.18 top_edges 0.3 shoulder_edges
    export_fixture synthetic_coupled_rounds outer
}

# One connected twelve-edge round network with all eight spherical corners.
proc spherical_rounds {} {
    box base 6.7 5.2 3.8
    compound {*}[explode base E] all_edges
    fillet outer base 0.4 all_edges
    export_fixture synthetic_spherical_rounds outer
}

# Exact cubic side profile. Tools meet their host at the authored cap,
# not an approximate intersection of a swept spline and a plane.
proc spline_relief_tool {name x y z depth} {
    uplevel 1 {
        polyline side0 0 0 0 1.4 0 0 1.4 0.6 0
        bsplinecurve arch 3 2 0 4 1 4 1.4 0.6 0 1 1.4 1.4 0 1 0 1.7 0 1 0 0.6 0 1
        mkedge side1 arch
        polyline side2 0 0.6 0 0 0 0
        wire outline side0 side1 side2
        mkplane profile outline
    }
    uplevel 1 [list prism $name profile 0 0 $depth]
    uplevel 1 [list ttranslate $name $x $y $z]
}

proc spline_reliefs {} {
    # Two positive and two negative cubic features on separate host planes.
    box base 12 8 3
    box top 6 0 3 6 8 1.3
    bfuse host base top
    unifysamedom host host
    spline_relief_tool tool 2 2 3 0.2
    bfuse body host tool
    spline_relief_tool tool 8 4 4.3 0.2
    bfuse body body tool
    spline_relief_tool tool 2 5 2.85 0.15
    bcut body body tool
    spline_relief_tool tool 8 1 4.15 0.15
    bcut body body tool
    unifysamedom body body
    export_fixture synthetic_stepped_spline_relief body

    # Two repeated blind tools and a deeper tool with the same profile.
    box host 12 8 3
    set body host
    foreach {x y z depth} {1 1 2.8 0.2 5 1 2.8 0.2 8 4 2.7 0.3} {
        spline_relief_tool tool $x $y $z $depth
        bcut recessed $body tool
        unifysamedom recessed recessed
        set body recessed
    }
    export_fixture synthetic_blind_spline_recesses $body
}

# Operate only on this generator's ordinary OCCT DATA records. STEP's
# optional chart curves are removed in favor of their identical 3D carriers.
# Prune the now-unreferenced chart subgraphs, without touching shared data.
proc record_refs {record} {
    set refs {}
    foreach {match id} [regexp -all -inline {#([0-9]+)} $record] {
        lappend refs $id
    }
    return $refs
}

proc prune_chart_curves {records_var} {
    upvar 1 $records_var records
    set aliases {}
    set pending {}
    dict for {id record} $records {
        if {[string match "SURFACE_CURVE(*" $record] || [string match "SEAM_CURVE(*" $record]} {
            set refs [record_refs $record]
            dict set aliases $id [lindex $refs 0]
            lappend pending {*}$refs
            dict unset records $id
        }
    }
    dict for {id record} $records {
        if {[regexp {^EDGE_CURVE\('',#([0-9]+),#([0-9]+),#([0-9]+),\.([TF])\.\)$} $record -> a b support sense] &&
            [dict exists $aliases $support]} {
            dict set records $id "EDGE_CURVE('',#$a,#$b,#[dict get $aliases $support],.$sense.)"
        }
    }
    set inbound {}
    dict for {id record} $records {
        foreach ref [record_refs $record] {
            if {![dict exists $records $ref]} {error "dangling authored reference #$ref"}
            dict incr inbound $ref
        }
    }
    while {[llength $pending]} {
        set id [lindex $pending end]
        set pending [lrange $pending 0 end-1]
        if {![dict exists $records $id] || ([dict exists $inbound $id] && [dict get $inbound $id] != 0)} {
            continue
        }
        foreach ref [record_refs [dict get $records $id]] {
            dict incr inbound $ref -1
            if {[dict get $inbound $ref] == 0} {lappend pending $ref}
        }
        dict unset records $id
    }
    dict for {id record} $records {
        if {[string match "PCURVE(*" $record]} {error "chart curve #$id was not private"}
    }
}

proc read_authored_step {path} {
    set fp [open $path rb]
    set text [read $fp]
    close $fp
    set records {}
    foreach {match id record} [regexp -all -inline -lineanchor {^#([0-9]+) = ([^;]*);} $text] {
        dict set records $id $record
    }
    if {![dict size $records]} {error "empty authored STEP DATA"}
    return [list $text $records]
}

proc write_authored_step {path text records} {
    set data ""
    foreach id [lsort -integer [dict keys $records]] {
        foreach ref [record_refs [dict get $records $id]] {
            if {![dict exists $records $ref]} {error "dangling authored reference #$ref"}
        }
        append data "#$id = [dict get $records $id];\n"
    }
    set begin [string first "DATA;" $text]
    set end [string last "ENDSEC;" $text]
    set fp [open $path wb]
    puts -nonewline $fp "[string range $text 0 [expr {$begin+4}]]\n$data[string range $text $end end]"
    close $fp
}

# These authored hole loops are planar, axis-aligned polygons, with each
# hole strictly inside the outer wire's bounding rectangle. For every
# multi-bound face, explicitly check this authored geometry invariant.
proc polygon_bound_extent {records bound} {
    set loop [lindex [record_refs [dict get $records $bound]] 0]
    set low {Inf Inf Inf}
    set high {-Inf -Inf -Inf}
    foreach oriented [record_refs [dict get $records $loop]] {
        set edge [lindex [record_refs [dict get $records $oriented]] 0]
        foreach vertex [lrange [record_refs [dict get $records $edge]] 0 1] {
            set point [lindex [record_refs [dict get $records $vertex]] 0]
            if {![regexp {^CARTESIAN_POINT\('',\(([^,]+),([^,]+),([^,]+)\)\)$} [dict get $records $point] -> x y z]} {
                error "expected authored polygon vertex"
            }
            set low [lmap a $low b [list $x $y $z] {expr {min($a,$b)}}]
            set high [lmap a $high b [list $x $y $z] {expr {max($a,$b)}}]
        }
    }
    return [list $low $high]
}

proc contains_polygon_hole {outer inner} {
    lassign $outer outer_low outer_high
    lassign $inner inner_low inner_high
    set strict 0
    foreach a $outer_low b $outer_high c $inner_low d $inner_high {
        if {$a>$c || $b<$d} {return 0}
        if {$a<$c && $b>$d} {incr strict}
    }
    return [expr {$strict==2}]
}

proc mark_authored_polygon_outer_bounds {records_var} {
    upvar 1 $records_var records
    dict for {id record} $records {
        if {![string match "ADVANCED_FACE(*" $record]} {continue}
        set bounds [lrange [record_refs $record] 0 end-1]
        set outer ""
        if {[llength $bounds]==1} {
            set outer [lindex $bounds 0]
        } else {
            set extents {}
            foreach bound $bounds {
                dict set extents $bound [polygon_bound_extent $records $bound]
            }
            foreach bound $bounds {
                set contains 1
                foreach other $bounds {
                    if {$other != $bound && ![contains_polygon_hole [dict get $extents $bound] [dict get $extents $other]]} {
                        set contains 0
                    }
                }
                if {$contains} {
                    if {$outer ne ""} {error "ambiguous authored polygon outer wire"}
                    set outer $bound
                }
            }
        }
        if {$outer eq ""} {error "missing authored polygon outer wire"}
        set bound [dict get $records $outer]
        if {![regsub {^FACE_BOUND\(} $bound {FACE_OUTER_BOUND(} bound]} {
            error "unexpected authored face bound"
        }
        dict set records $outer $bound
    }
}

# Retain the complete 3-D boundary while dropping optional private
# parametric chart records in fixtures whose tests use 3-D carriers.
proc encode_3d_carriers {path} {
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    write_authored_step $path $text $records
}

proc encode_periodic_rail {path} {
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    mark_authored_polygon_outer_bounds records
    write_authored_step $path $text $records
}

# One fused rail with an independently modeled tooth/gap motif and square
# through-holes. Three lengths are generated directly in OCCT, never by
# our resize editor, so the target geometry is an independent oracle.
proc periodic_rails {} {
    foreach sites {6 7 8} {
        set pitch 5.
        set length [expr {$sites*$pitch}]
        set outline [list 0 0 0 $length 0 0 $length 3 0]
        for {set i [expr {$sites-1}]} {$i >= 0} {incr i -1} {
            set x [expr {$i*$pitch}]
            foreach {dx y} {4 3 3.5 5 1.5 5 1 3} {
                lappend outline [expr {$x+$dx}] $y 0
            }
        }
        lappend outline 0 3 0 0 0 0
        polyline w {*}$outline
        mkplane f w
        prism body f 0 0 2
        for {set i 0} {$i < $sites} {incr i} {
            set x [expr {$i*$pitch}]
            box hole [expr {$x+1.6}] 0.8 -1 1.4 1.4 4
            bcut body body hole
        }
        unifysamedom rail body
        export_fixture synthetic_periodic_rail_$sites rail
        encode_periodic_rail synthetic_periodic_rail_$sites.step
    }
}

# Exact tensor-product re-encoding of the authored cubic extrusion sides.
# Keep the original cubic u basis. The optional private chart records
# have been removed, so use a unit v interval for the exact affine sweep:
# v=0 is the host cap and v=1 is the cutter floor.
# Recover both stations from the independently authored face's actual
# boundary vertices, not a separately supplied cap height. A single
# specimen may have unrelated positive and negative relief heights.
proc authored_strip_stations {records} {
    set stations {}
    dict for {id record} $records {
        if {![string match "ADVANCED_FACE(*" $record]} {continue}
        set refs [record_refs $record]
        set surface [lindex $refs end]
        if {![string match "SURFACE_OF_LINEAR_EXTRUSION(*" [dict get $records $surface]]} {continue}
        set heights {}
        foreach bound [lrange $refs 0 end-1] {
            set loop [lindex [record_refs [dict get $records $bound]] 0]
            foreach oriented [record_refs [dict get $records $loop]] {
                set edge [lindex [record_refs [dict get $records $oriented]] 0]
                foreach vertex [lrange [record_refs [dict get $records $edge]] 0 1] {
                    lappend heights [lindex [authored_vertex_xyz $records $vertex] 2]
                }
            }
        }
        set heights [lsort -real -unique $heights]
        if {[llength $heights]!=2 || [dict exists $stations $surface]} {
            error "expected one owned strip with two authored cap stations #$surface"
        }
        dict set stations $surface $heights
    }
    return $stations
}

proc encode_spline_strips {path expected_count} {
    lassign [read_authored_step $path] text records
    set next [lindex [lsort -integer [dict keys $records]] end]
    prune_chart_curves records
    set stations [authored_strip_stations $records]
    set count 0
    dict for {id record} $records {
        if {![regexp {^SURFACE_OF_LINEAR_EXTRUSION\('',#([0-9]+),#([0-9]+)\)$} $record -> curve vector]} {continue}
        set profile [dict get $records $curve]
        regsub -all {\s+} $profile "" profile
        set poles [record_refs $profile]
        if {![regexp {^B_SPLINE_CURVE_WITH_KNOTS\('',3,\([^)]*\),\.UNSPECIFIED\.,\.F\.,\.F\.,\(([^)]*)\),\(([^)]*)\),\.[A-Z_]+\.\)$} $profile -> multiplicities knots] ||
            ![regexp {^VECTOR\('',#([0-9]+),1\.\)$} [dict get $records $vector] -> direction] ||
            ![regexp {^DIRECTION\('',\(-?0\.,-?0\.,-1\.\)\)$} [dict get $records $direction]]} {
            error "unexpected authored cubic extrusion #$id"
        }
        lassign [dict get $stations $id] base_height cap_height
        set rows {}
        foreach pole $poles {
            if {![regexp {^CARTESIAN_POINT\('',\(([^,]+),([^,]+),([^,]+)\)\)$} [dict get $records $pole] -> x y z]} {
                error "unexpected authored pole #$pole"
            }
            if {abs($base_height-$z)>1e-14} {error "profile is not at the authored lower station"}
            incr next
            dict set records $next "CARTESIAN_POINT('',($x,$y,$cap_height))"
            lappend rows "(#$next,#$pole)"
        }
        dict set records $id "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,([join $rows ,]),.UNSPECIFIED.,.F.,.F.,.F.,($multiplicities),(2,2),($knots),(0.,1.),.UNSPECIFIED.)"
        incr count
    }
    if {$count != $expected_count} {error "unexpected authored tensor-product strip count"}
    write_authored_step $path $text $records
}

# Nine distinct depths, thirteen cubic relief instances. This exercises
# batched planar contact and repeated-profile reuse without unrelated CAD.
proc batched_spline_reliefs {} {
    box host 20 15 3
    set body host
    set i 0
    foreach depth {0.05 0.075 0.1 0.125 0.15 0.2 0.225 0.25 0.3 0.05 0.1 0.15 0.3} {
        set x [expr {1+3.5*($i%4)}]
        set y [expr {1+3*($i/4)}]
        spline_relief_tool tool $x $y [expr {3-$depth}] $depth
        bcut edited $body tool
        unifysamedom edited edited
        set body edited
        incr i
    }
    export_fixture synthetic_batched_spline_reliefs $body
    encode_spline_strips synthetic_batched_spline_reliefs.step 13
}

# Construct a single shared product representation from the authored
# housing and two canonical pin solids. All exported component placements
# must be identity, so flattening cannot silently move source geometry.
proc authored_frame {records placement} {
    set frame {}
    foreach ref [record_refs [dict get $records $placement]] {
        lappend frame [dict get $records $ref]
    }
    return $frame
}

proc retain_authored_closure {records roots} {
    set kept {}
    while {[llength $roots]} {
        set id [lindex $roots end]
        set roots [lrange $roots 0 end-1]
        if {[dict exists $kept $id]} {continue}
        set record [dict get $records $id]
        dict set kept $id $record
        lappend roots {*}[record_refs $record]
    }
    return $kept
}

proc push_authored_record {records_var next_var record} {
    upvar 1 $records_var records $next_var next
    incr next
    dict set records $next $record
    return $next
}

proc encode_coupled_header {path sites} {
    lassign [read_authored_step $path] text records
    set root ""
    set solids {}
    set transforms 0
    dict for {id record} $records {
        if {[string match "SHAPE_REPRESENTATION(*" $record]} {
            if {$root ne ""} {error "multiple authored assembly roots"}
            set root $id
        } elseif {[string match "MANIFOLD_SOLID_BREP(*" $record]} {
            lappend solids $id
        } elseif {[string match "ITEM_DEFINED_TRANSFORMATION(*" $record]} {
            lassign [record_refs $record] a b
            if {[authored_frame $records $a] ne [authored_frame $records $b]} {
                error "nonidentity authored assembly placement"
            }
            incr transforms
        }
    }
    if {$root eq "" || [llength $solids]!=3 || $transforms!=3} {
        error "expected housing and two canonical pin rows"
    }
    set parent_refs [record_refs [dict get $records $root]]
    set placement [lindex $parent_refs 0]
    set context [lindex $parent_refs end]
    lassign [record_refs [dict get $records $placement]] origin axis ref
    if {[dict get $records $origin] ne "CARTESIAN_POINT('',(0.,0.,0.))"} {
        error "expected identity map origin"
    }
    lassign $solids housing pin0 pin1
    set product ""
    dict for {id record} $records {
        if {[string match "SHAPE_DEFINITION_REPRESENTATION(*" $record] &&
            [lindex [record_refs $record] end]==$root} {
            if {$product ne ""} {error "duplicate authored product root"}
            set product $id
        }
    }
    if {$product eq ""} {error "missing authored product root"}
    set items [list #$placement #$housing]
    set styles {}
    set next [lindex [lsort -integer [dict keys $records]] end]
    set color [push_authored_record records next "COLOUR_RGB('pins',0.7,0.5,0.15)"]
    set fc [push_authored_record records next "FILL_AREA_STYLE_COLOUR('',#$color)"]
    set fill [push_authored_record records next "FILL_AREA_STYLE('',(#$fc))"]
    set sf [push_authored_record records next "SURFACE_STYLE_FILL_AREA(#$fill)"]
    set side [push_authored_record records next "SURFACE_SIDE_STYLE('',(#$sf))"]
    set usage [push_authored_record records next "SURFACE_STYLE_USAGE(.BOTH.,#$side)"]
    set assignment [push_authored_record records next "PRESENTATION_STYLE_ASSIGNMENT((#$usage))"]
    foreach pin [list $pin0 $pin1] {
        set rep [push_authored_record records next "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#$placement,#$pin),#$context)"]
        set map [push_authored_record records next "REPRESENTATION_MAP(#$placement,#$rep)"]
        for {set site 0} {$site<$sites} {incr site} {
            set point [push_authored_record records next "CARTESIAN_POINT('',([expr {5*$site}].,0.,0.))"]
            set target [push_authored_record records next "AXIS2_PLACEMENT_3D('',#$point,#$axis,#$ref)"]
            set item [push_authored_record records next "MAPPED_ITEM('',#$map,#$target)"]
            lappend items #$item
            lappend styles #[push_authored_record records next "STYLED_ITEM('',(#$assignment),#$item)"]
        }
    }
    dict set records $root "SHAPE_REPRESENTATION('',([join $items ,]),#$context)"
    set presentation [push_authored_record records next "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',([join $styles ,]),#$context)"]
    set records [retain_authored_closure $records [list $product $presentation]]
    prune_chart_curves records
    mark_authored_polygon_outer_bounds records
    write_authored_step $path $text $records
}

proc coupled_headers {} {
    foreach sites {6 8} {
        box housing 0 0 0 [expr {5*$sites}] 5 2
        for {set site 0} {$site<$sites} {incr site} {
            foreach y {1.25 3.75} {
                set x [expr {5*$site+2.5}]
                box cutter [expr {$x-0.8}] [expr {$y-0.7}] -0.5 1.6 1.4 3
                bcut housing housing cutter
            }
        }
        unifysamedom housing housing
        box pin0 2.15 0.95 -0.8 0.7 0.6 4
        box pin1 2.15 3.45 -0.8 0.7 0.6 4
        compound housing pin0 pin1 header
        export_fixture synthetic_coupled_header_$sites header 3
        encode_coupled_header synthetic_coupled_header_$sites.step $sites
    }
}

# Construct actual planar side facets, including a triangular wall where
# consecutive corners meet at a limiting section. Unlike thrusections,
# this does not encode geometrically planar walls as generic spline surfaces.
proc planar_station_solid {name sections} {
    set faces {}
    for {set j 0} {$j<[llength $sections]} {incr j} {
        set pts [lindex $sections $j]
        if {$j==0 || $j==[llength $sections]-1} {
            set cap {}
            foreach point $pts {
                if {![llength $cap] || $point ne [lindex $cap end]} {lappend cap $point}
            }
            if {[lindex $cap 0] eq [lindex $cap end]} {set cap [lrange $cap 0 end-1]}
            uplevel 1 [list polyline capwire {*}[concat {*}$cap [lindex $cap 0]]]
            set face cap_$j
            uplevel 1 [list mkplane $face capwire]
            lappend faces $face
        }
        if {$j>0} {
            if {[llength $prev] != [llength $pts]} {error "incompatible authored sections"}
            for {set i 0} {$i<[llength $pts]} {incr i} {
                set k [expr {($i+1)%[llength $pts]}]
                set corners {}
                foreach point [list [lindex $prev $i] [lindex $prev $k] [lindex $pts $k] [lindex $pts $i]] {
                    if {![llength $corners] || $point ne [lindex $corners end]} {lappend corners $point}
                }
                if {[lindex $corners 0] eq [lindex $corners end]} {set corners [lrange $corners 0 end-1]}
                if {[llength $corners]<3} {error "collapsed authored wall"}
                uplevel 1 [list polyline sw {*}[concat {*}$corners [lindex $corners 0]]]
                set face side_${j}_${i}
                uplevel 1 [list mkplane $face sw]
                lappend faces $face
            }
        }
        set prev $pts
    }
    uplevel 1 [list mkvolume $name {*}$faces]
}

proc rectangular_stations {dimensions} {
    set sections {}
    foreach spec $dimensions {
        lassign $spec x y z
        lappend sections [list [list -$x -$y $z] [list $x -$y $z] [list $x $y $z] [list -$x $y $z]]
    }
    return $sections
}

proc tapered_reliefs {} {
    planar_station_solid host [rectangular_stations {{5 4 0} {5 4 1.2} {4.5 3.7 2.5} {4 3.2 4}}]
    export_fixture synthetic_multistation_taper host
    spline_relief_tool recess -2.5 -1.6 3.8 0.2
    bcut body host recess
    spline_relief_tool boss 0.5 0.5 4 0.25
    bfuse body body boss
    unifysamedom body body
    export_fixture synthetic_tapered_spline_reliefs body

    planar_station_solid bore [rectangular_stations {{1.4 1.2 0} {1 0.8 4}}]
    bcut hollow host bore
    spline_relief_tool recess -3.4 -2.5 3.8 0.2
    bcut body hollow recess
    spline_relief_tool boss 1.7 1.3 4 0.25
    bfuse body body boss
    unifysamedom body body
    export_fixture synthetic_hollow_tapered_reliefs body

    planar_station_solid limiting {{{0 0 0} {4 0 0} {3 2 0} {1 2 0}} {{0 0 3} {4 0 3} {2 4 3} {2 4 3}}}
    pcylinder bore 0.3 3
    ttranslate bore 2 0.8 0
    bcut body limiting bore
    unifysamedom body body
    export_fixture synthetic_limiting_hollow_loft body
}

# Keep the batched-feature recovery case on a genuinely non-prismatic host.
proc batched_tapered_reliefs {} {
    planar_station_solid host [rectangular_stations {{10 8 0} {10 8 1.2} {9.5 7.7 2.5} {9 7.2 4}}]
    set body host
    set i 0
    foreach depth {0.05 0.075 0.1 0.125 0.15 0.2 0.225 0.25 0.3 0.05 0.1 0.15 0.3} {
        set x [expr {-7+4*($i%4)}]
        set y [expr {-5+3*($i/4)}]
        spline_relief_tool tool $x $y [expr {4-$depth}] $depth
        bcut edited $body tool
        unifysamedom edited edited
        set body edited
        incr i
    }
    export_fixture synthetic_batched_tapered_reliefs $body
}

# A bent strip with concentric circular carriers. Its two terminal cross
# sections lie in perpendicular planes, making independent end tools useful.
proc bent_strap {name width thickness} {
    set angle_pi [expr {acos(-1)}]
    set inner [expr {1-$thickness}]
    uplevel 1 [list polyline side0 0 0 0 0 4 0]
    uplevel 1 [list circle outer_circle 1 4 0 0 0 1 1 0 0 1]
    uplevel 1 [list mkedge outer_arc outer_circle [expr {$angle_pi/2}] $angle_pi]
    uplevel 1 [list polyline side1 1 5 0 4 5 0 4 [expr {4+$inner}] 0 1 [expr {4+$inner}] 0]
    uplevel 1 [list circle inner_circle 1 4 0 0 0 1 1 0 0 $inner]
    uplevel 1 [list mkedge inner_arc inner_circle [expr {$angle_pi/2}] $angle_pi]
    uplevel 1 [list polyline side2 $thickness 4 0 $thickness 0 0 0 0 0]
    uplevel 1 [list wire strap_wire side0 outer_arc side1 inner_arc side2]
    uplevel 1 [list mkplane strap_face strap_wire]
    uplevel 1 [list prism $name strap_face 0 0 $width]
}

proc bent_material_solids {} {
    bent_strap strap 0.6 0.4
    export_fixture synthetic_thin_bend strap
    planar_station_solid left_tip {{{0 0 0} {.4 0 0} {.4 0 .6} {0 0 .6}} {{.08 -.5 .09} {.32 -.5 .09} {.32 -.5 .51} {.08 -.5 .51}}}
    planar_station_solid right_tip {{{4 4.6 0} {4 5 0} {4 5 .6} {4 4.6 .6}} {{4.7 4.68 .08} {4.7 4.92 .08} {4.7 4.92 .52} {4.7 4.68 .52}}}
    bfuse body strap left_tip
    bfuse body body right_tip
    unifysamedom body body
    export_fixture synthetic_ruled_bend body

    # Rounded end in the original extrusion plane: the full body is still
    # one exact extrusion, not a union of multiple partial material cores.
    set angle_pi [expr {acos(-1)}]
    polyline tab_lines 0 0 0 .4 0 0 .4 -1 0
    circle nose .2 -1 0 0 0 1 1 0 0 .2
    mkedge tab_arc nose $angle_pi [expr {2*$angle_pi}]
    polyline tab_back 0 -1 0 0 0 0
    wire tab_wire tab_lines tab_arc tab_back
    mkplane tab_face tab_wire
    prism tab tab_face 0 0 .6
    bfuse body strap tab
    unifysamedom body body
    export_fixture synthetic_tabbed_bend body

    # Same connection, but the semicircular end is in the transverse plane;
    # neither original extrusion axis alone can describe the complete solid.
    polyline tab_lower 0 0 0 0 -1 0
    circle nose 0 -1 .3 1 0 0 0 1 0 .3
    mkedge tab_arc nose [expr {$angle_pi/2}] [expr {3*$angle_pi/2}]
    polyline tab_upper 0 -1 .6 0 0 .6 0 0 0
    wire tab_wire tab_lower tab_arc tab_upper
    mkplane tab_face tab_wire
    prism tab tab_face .4 0 0
    bfuse body strap tab
    unifysamedom body body
    export_fixture synthetic_transverse_tab_bend body
}

# Independent host Boolean and mixed straight/circular section regression
# bodies. The cubic tools meet exactly coincident cap planes.
proc relief_host_variants {} {
    box a 0 0 0 12 6 3
    box b 3 -2 0 6 10 2
    bfuse host a b
    unifysamedom host host
    spline_relief_tool tool 1 1 2.8 .2
    bcut body host tool
    spline_relief_tool tool 4 -1.8 1.8 .2
    bcut body body tool
    unifysamedom body body
    export_fixture synthetic_boolean_host_reliefs body

    box base 0 0 0 10 8 2
    capsule top 2 4 2 6 2 1
    bfuse host base top
    unifysamedom host host
    spline_relief_tool tool 3 3.2 2.8 .2
    bcut body host tool
    unifysamedom body body
    export_fixture synthetic_mixed_section_relief body

    # Two unequal rounded stations expose an additional local feature layer.
    capsule base 0 0 2 6 0 .9
    capsule top .4 .25 1.4 5.2 .9 2.1
    bfuse host base top
    unifysamedom host host
    spline_relief_tool tool 1 -.4 2.8 .2
    bcut body host tool
    unifysamedom body body
    export_fixture synthetic_layered_capsule_relief body
}

# Two cubic Bezier spans, with x reversing and y reversing near both
# terminals. The profile is embedded by separated span hulls, not by
# monotonicity of either coordinate. Retain the exact source knot vector.
proc turning_spline_relief {} {
    polyline side0 0 0 0 -1 0 0 -1 4 0 0 4 0
    bsplinecurve turning 3 3 0 4 0.5 3 1 4 0 0 0 1 1 -.001 0 1 2 1 0 1 2 2 0 1 2 3 0 1 1 4.001 0 1 0 4 0 1
    mkedge side1 turning
    wire w side0 side1
    mkplane f w
    prism tool f 0 0 .2
    ttranslate tool 4 1 2.8
    box host 12 8 3
    bcut body host tool
    unifysamedom body body
    export_fixture synthetic_turning_spline_relief body
    encode_spline_strips synthetic_turning_spline_relief.step 1
}

# Independent caps along different axes. Two full curved straps require
# distinct extrusion axes, and a rounded terminal tab adds a third.
proc orthogonal_material_solids {} {
    bent_strap a .6 .4
    bent_strap b .4 .6
    trotate b 0 0 0 1 0 1 180
    bfuse body a b
    unifysamedom body body
    export_fixture synthetic_double_bend body
    encode_3d_carriers synthetic_double_bend.step

    ttranslate b 0 -1 0
    box connector 0 -1 0 .4 1 .6
    bfuse body a connector
    bfuse body body b
    unifysamedom body body
    set angle_pi [expr {acos(-1)}]
    polyline edge0 4 4.6 0 5 4.6 0
    circle end_arc 5 4.6 .3 0 -1 0 1 0 0 .3
    mkedge edge1 end_arc [expr {-$angle_pi/2}] [expr {$angle_pi/2}]
    polyline edge2 5 4.6 .6 4 4.6 .6 4 4.6 0
    wire tab_wire edge0 edge1 edge2
    mkplane f tab_wire
    prism tab f 0 .4 0
    bfuse body body tab
    unifysamedom body body
    export_fixture synthetic_three_axis_bend body
    encode_3d_carriers synthetic_three_axis_bend.step
}

# Two perpendicular bends on one uniform-thickness sheet. A separate
# flat tab cannot be merged into either bend extrusion without changing
# its finite extent. Change the tab geometry between the two specimens.
proc formed_sheet_solids {} {
    bent_strap a .6 .2
    bent_strap b 1 .2
    trotate b 0 0 0 1 0 0 90
    ttranslate b 0 1.5 1.
    box connector 0 .5 .6 .2 1 .4
    bfuse host a connector
    bfuse host host b
    unifysamedom host host
    foreach {name y width height} {
        synthetic_formed_sheet_tab 1.8 .9 .8
        synthetic_formed_sheet_wide_tab 2.0 1.3 1.1
    } {
        box tab 0 $y .6 .2 $width $height
        bfuse body host tab
        unifysamedom body body
        export_fixture $name body
        encode_3d_carriers $name.step
    }
}

# Rear cap is intact, but two distinct ruled terminal shoulders occlude
# parts of the forward cap. The circular bore is invariant through the core.
proc partial_cap_ruled_ends {} {
    polyline outline 0 0 0 8 0 0 8 4 0 6 4 0 6 6 0 2 6 0 2 4 0 0 4 0 0 0 0
    mkplane f outline
    prism host f 0 0 4
    pcylinder hole .6 4
    ttranslate hole 4 2 0
    bcut host host hole
    planar_station_solid tip0 {{{.5 .5 4} {2.5 .5 4} {2.5 3.5 4} {.5 3.5 4}} {{.8 .8 5} {2.2 .8 5} {2.2 3.2 5} {.8 3.2 5}}}
    planar_station_solid tip1 {{{5.5 .5 4} {7.5 .5 4} {7.5 3.5 4} {5.5 3.5 4}} {{5.8 .8 5.2} {7.2 .8 5.2} {7.2 3.2 5.2} {5.8 3.2 5.2}}}
    bfuse body host tip0
    bfuse body body tip1
    unifysamedom body body
    export_fixture synthetic_partial_bored_cap body
}

# One full annular cap, one partially occluded annular cap, and an
# independently extruded nonconvex hook meeting only part of the lower rim.
proc hooked_tube {} {
    box outer 2 2 2.5
    box bore .3 .3 0 1.4 1.4 2.5
    bcut tube outer bore
    polyline hook_wire .6 0 0 .6 0 -.3 .6 .7 -.6 .6 .7 -.8 .6 1 -.8 .6 1 -.4 .6 .3 -.1 .6 .3 0 .6 0 0
    mkplane f hook_wire
    prism hook f .65 0 0
    bfuse body tube hook
    unifysamedom body body
    export_fixture synthetic_hooked_tube body
    encode_3d_carriers synthetic_hooked_tube.step
}

# Share each pair of independently authored spherical halves' carrier,
# with a deliberately misaligned private chart. Preserve every 3-D
# meridian and latitude trim; no pcurve may depend on the old chart.
proc encode_split_sphere_charts {path} {
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    set groups {}
    dict for {id record} $records {
        if {![regexp {^SPHERICAL_SURFACE\('',#([0-9]+),([^,]+)\)$} $record -> placement radius]} {continue}
        set center [lindex [record_refs [dict get $records $placement]] 0]
        dict lappend groups [list [dict get $records $center] $radius] [list $id $center]
    }
    if {[dict size $groups]!=3} {error "expected three authored sphere centers"}
    set next [lindex [lsort -integer [dict keys $records]] end]
    set axis [push_authored_record records next "DIRECTION('',(1.,0.,0.))"]
    set reference [push_authored_record records next "DIRECTION('',(0.,0.,1.))"]
    dict for {key members} $groups {
        if {[llength $members]!=2} {error "expected two independent spherical halves"}
        lassign [lindex $members 0] keep center
        lassign [lindex $members 1] discard ignored
        lassign $key point radius
        set placement [push_authored_record records next "AXIS2_PLACEMENT_3D('',#$center,#$axis,#$reference)"]
        dict set records $keep "SPHERICAL_SURFACE('',#$placement,$radius)"
        set users 0
        dict for {id record} $records {
            if {![string match "ADVANCED_FACE(*" $record]} {continue}
            set carrier [lindex [record_refs $record] end]
            if {$carrier==$discard} {
                if {![regsub [format {#%s,(\.[TF]\.\))$} $discard] $record [format {#%s,\1} $keep] record]} {
                    error "unexpected sphere face reference"
                }
                dict set records $id $record
                incr users
            } elseif {$carrier==$keep} {
                incr users
            }
        }
        if {$users!=2} {error "expected two spherical chart users"}
        dict unset records $discard
    }
    write_authored_step $path $text $records
}

# Six blind square recesses and three spherical caps. The caps are
# modeled as azimuth halves so no periodic seam is needed in the STEP
# trim representation. Equal-radius bosses exercise repeated tools.
proc split_spherical_reliefs {} {
    box body 20 12 3
    foreach {x y r depth} {2 7 .55 .2 5 7 .55 .2 8 7 .65 .35 11 7 .7 .25 14 7 .6 .3 17 7 .6 .3} {
        box tool [expr {2*$r}] [expr {2*$r}] $depth
        ttranslate tool [expr {$x-$r}] [expr {$y-$r}] [expr {3-$depth}]
        bcut body body tool
    }
    unifysamedom body body
    foreach {x y radius} {3 3 .6 8 3 .8 13 3 .6} {
        psphere half $radius 180
        copy half other
        trotate other 0 0 0 0 0 1 180
        ttranslate half $x $y [expr {3-.6*$radius}]
        ttranslate other $x $y [expr {3-.6*$radius}]
        bfuse body body half
        bfuse body body other
    }
    export_fixture synthetic_split_spherical_reliefs body
    encode_split_sphere_charts synthetic_split_spherical_reliefs.step
}

# Exercise high-cardinality feature recovery, not just small isolated
# tools. Both signed polarities and two distinct host cap planes occur.
# The two grids never intersect the stepped host's shared side wall.
proc large_stepped_reliefs {} {
    box base 24 28 3
    box raised 12 0 3 12 28 1.2
    bfuse host base raised
    unifysamedom host host
    copy host body
    for {set i 0} {$i<48} {incr i} {
        set x [expr {1+2.6*($i%4)+12*(($i%8)>=4)}]
        set y [expr {1+4*($i/8)}]
        set cap [expr {$x<12 ? 3. : 4.2}]
        set depth [expr {.05+.025*($i%7)}]
        if {$i%5==0} {
            spline_relief_tool tool $x $y $cap $depth
            bfuse body body tool
        } else {
            spline_relief_tool tool $x $y [expr {$cap-$depth}] $depth
            bcut body body tool
        }
    }
    unifysamedom body body
    export_fixture synthetic_large_stepped_reliefs body
    encode_3d_carriers synthetic_large_stepped_reliefs.step
}

# A partial chamfer on the top/front edge. It ends inside the edge's
# interval, exposing a triangular terminal whose third vertex is
# exactly the surviving sharp corner. Inverse treatment must consume
# that triangle and reuse the vertex rather than create a duplicate.
proc contracting_chamfer {} {
    box host 6 4 3
    polyline outline 0 0 3 0 0 2.6 0 .4 3 0 0 3
    mkplane f outline
    prism cutter f 2 0 0
    bcut body host cutter
    unifysamedom body body
    export_fixture synthetic_contracting_chamfer body
    encode_3d_carriers synthetic_contracting_chamfer.step
}

# Independent corner cuts preserve the box's mixed forward and reversed
# carrier chart orientations. The four unequal setbacks distinguish the
# actual chamfers from incidental neighboring planar strips. Both caps
# have an outer octagon and a circular inner wire.
proc mixed_carrier_chamfers {} {
    box body 6 4 3
    foreach triangle {
        {{0 0 0} {.2 0 0} {0 .2 0}}
        {{6 0 0} {6 .3 0} {5.7 0 0}}
        {{6 4 0} {5.6 4 0} {6 3.6 0}}
        {{0 4 0} {0 3.5 0} {.5 4 0}}
    } {
        polyline w {*}[concat {*}$triangle [lindex $triangle 0]]
        mkplane f w
        prism cutter f 0 0 3
        bcut body body cutter
    }
    pcylinder cutter .6 3
    ttranslate cutter 3 2 0
    bcut body body cutter
    unifysamedom body body
    export_fixture synthetic_mixed_carrier_chamfers body
}

# A closed cubic pocket cutter with an inner square wire leaves a
# material island. On the second host it coexists with another pocket
# and a non-prismatic three-slab sectional transition.
proc nested_cubic_reliefs {} {
    foreach mode {box union} {
        box host 12 8 3
        if {$mode eq "union"} {
            box upper 2 -2 0 7 12 2
            bfuse host host upper
            unifysamedom host host
        }
        spline_relief_tool tool 2 2 2.8 .2
        box island 2.4 2.25 2.8 .35 .35 .2
        bcut tool tool island
        bcut body host tool
        if {$mode eq "union"} {
            spline_relief_tool tool 7 4 2.8 .2
            bcut body body tool
        }
        unifysamedom body body
        export_fixture synthetic_nested_cubic_$mode body
    }
}

# Exact de Casteljau children of the authored cubic tool. Independent
# cubic supports meet at the common seam; neither is a trim of a longer
# exporter-dependent support.
proc split_cubic_tool {name x y z depth} {
    uplevel 1 {
        polyline side0 0 0 0 1.4 0 0 1.4 .6 0
        bsplinecurve arc0 3 2 0 4 1 4 1.4 .6 0 1 1.4 1 0 1 1.05 1.275 0 1 .7 1.3125 0 1
        bsplinecurve arc1 3 2 0 4 1 4 .7 1.3125 0 1 .35 1.35 0 1 0 1.15 0 1 0 .6 0 1
        mkedge side1 arc0
        mkedge side2 arc1
        polyline side3 0 .6 0 0 0 0
        wire outline side0 side1 side2 side3
        mkplane profile outline
    }
    uplevel 1 [list prism $name profile 0 0 $depth]
    uplevel 1 [list ttranslate $name $x $y $z]
}

proc authored_vertex_xyz {records vertex} {
    set point [lindex [record_refs [dict get $records $vertex]] 0]
    if {![regexp {^CARTESIAN_POINT\('',\(([^,]+),([^,]+),([^,]+)\)\)$} [dict get $records $point] -> x y z]} {
        error "expected authored vertex coordinates"
    }
    return [list $x $y $z]
}

proc authored_points_match {a b} {
    foreach x $a y $b {
        if {abs($x-$y)>1e-12} {return 0}
    }
    return 1
}

# Insert a shared raw vertex in the linear seam. Both incident faces
# must traverse the same two subedges with opposite coedge orientation.
proc partition_authored_seam {path start end} {
    lassign [read_authored_step $path] text records
    set matches {}
    dict for {id record} $records {
        if {![regexp {^EDGE_CURVE\('',#([0-9]+),#([0-9]+),#([0-9]+),(\.[TF]\.)\)$} $record -> a b support sense]} {continue}
        if {![string match "LINE(*" [dict get $records $support]]} {continue}
        set p [authored_vertex_xyz $records $a]
        set q [authored_vertex_xyz $records $b]
        if {([authored_points_match $p $start] && [authored_points_match $q $end]) ||
            ([authored_points_match $q $start] && [authored_points_match $p $end])} {
            lappend matches [list $id $a $b $support $sense]
        }
    }
    if {[llength $matches]!=1} {error "expected one shared authored seam"}
    lassign [lindex $matches 0] edge a b support sense
    set next [lindex [lsort -integer [dict keys $records]] end]
    set midpoint [lmap x $start y $end {expr {0.5*($x+$y)}}]
    set point [push_authored_record records next "CARTESIAN_POINT('',([join $midpoint ,]))"]
    set vertex [push_authored_record records next "VERTEX_POINT('',#$point)"]
    set other [push_authored_record records next "EDGE_CURVE('',#$vertex,#$b,#$support,$sense)"]
    dict set records $edge "EDGE_CURVE('',#$a,#$vertex,#$support,$sense)"
    set senses {}
    dict for {id record} $records {
        if {![regexp {^ORIENTED_EDGE\('',\*,\*,#([0-9]+),(\.[TF]\.)\)$} $record -> underlying direction] ||
            $underlying!=$edge} {continue}
        lappend senses $direction
        set order [expr {$direction eq ".T." ? [list $edge $other] : [list $other $edge]}]
        lassign $order first second
        dict set records $id "ORIENTED_EDGE('',*,*,#$first,$direction)"
        set second_use [push_authored_record records next "ORIENTED_EDGE('',*,*,#$second,$direction)"]
        set users 0
        dict for {loop_id loop} $records {
            if {![string match "EDGE_LOOP(*" $loop]} {continue}
            if {[regsub [format {#%s([,)])} $id] $loop [format {#%s,#%s\1} $id $second_use] loop]} {
                dict set records $loop_id $loop
                incr users
            }
        }
        if {$users!=1} {error "expected exactly one owner of each seam coedge"}
    }
    if {[lsort $senses] ne {.F. .T.}} {error "expected opposing manifold seam uses"}
    write_authored_step $path $text $records
}

proc partitioned_spline_reliefs {} {
    box host 12 8 3
    split_cubic_tool tool 2 2 2.8 .2
    bcut body host tool
    export_fixture synthetic_partitioned_cubic body
    encode_spline_strips synthetic_partitioned_cubic.step 2
    set path synthetic_partitioned_raw_seam.step
    file copy -force synthetic_partitioned_cubic.step $path
    partition_authored_seam $path {2.7 3.3125 2.8} {2.7 3.3125 3.}
    lassign [read_authored_step $path] text records
    write_authored_step $path [string map {synthetic_partitioned_cubic synthetic_partitioned_raw_seam} $text] $records

    # A two-span C1 cubic with an interior knot of multiplicity two;
    # contrast the C0 seven-control turning specimen.
    box host 12 8 3
    polyline side0 0 0 0 1.4 0 0 1.4 .6 0
    bsplinecurve arch 3 3 0 4 0.5 2 1 4 1.4 .6 0 1 1.4 1 0 1 1.2 1.4 0 1 .4 1.4 0 1 0 1.1 0 1 0 .6 0 1
    mkedge side1 arch
    polyline side2 0 .6 0 0 0 0
    wire w side0 side1 side2
    mkplane f w
    prism tool f 0 0 .2
    ttranslate tool 2 2 2.8
    bcut body host tool
    unifysamedom body body
    export_fixture synthetic_multispan_cubic body
    encode_spline_strips synthetic_multispan_cubic.step 1
}

# Twenty-four shallow pockets on a non-prismatic four-station host.
# The separate cap chart is a different exact parameterization, not
# a copy of the carrier's parameter interval.
proc tapered_relief_array {} {
    planar_station_solid host [rectangular_stations {{12 10 0} {12 10 1.} {11.5 9.5 2.} {11 9 3.}}]
    copy host body
    for {set i 0} {$i<24} {incr i} {
        set x [expr {-9+3.5*($i%6)}]
        set y [expr {-7+4.*($i/6)}]
        set depth [expr {.05+.025*($i%9)}]
        spline_relief_tool tool $x $y [expr {3.-$depth}] $depth
        bcut body body tool
    }
    unifysamedom body body
    set name synthetic_tapered_relief_array
    export_fixture $name body
    set path $name.step
    encode_spline_strips $path 24
    lassign [read_authored_step $path] text records
    set changed 0
    set uncertainty 0
    dict for {id record} $records {
        if {[string match "UNCERTAINTY_MEASURE_WITH_UNIT(*" $record]} {
            if {![regsub {LENGTH_MEASURE\(1\.E-07\)} $record {LENGTH_MEASURE(1.E-05)} record]} {
                error "unexpected original authored precision"
            }
            dict set records $id $record
            incr uncertainty
        }
        if {!$changed && [string match "EDGE_CURVE(*" $record]} {
            set curve [lindex [record_refs $record] end]
            set basis [dict get $records $curve]
            if {[string match "B_SPLINE_CURVE_WITH_KNOTS(*" $basis]} {
                if {![regsub {\(0\.,1\.\)} $basis {(2.,3.)} basis]} {
                    error "expected unit cubic cap domain"
                }
                dict set records $curve $basis
                incr changed
            }
        }
    }
    if {$changed!=1 || $uncertainty!=1} {error "expected one independently recharted cap and one precision declaration"}
    write_authored_step $path $text $records
}

# Two independently authored cubic C1 curves turn within their control
# hulls, while the two opposing profile sides remain strictly disjoint.
proc double_arch_tool {name x y z depth} {
    uplevel 1 {
        polyline side0 0 0 0 2 0 0
        bsplinecurve arch1 3 3 0 4 .5 2 1 4 2 0 0 1 2.8 .2 0 1 2.1 .7 0 1 2.8 1.3 0 1 2.8 1.8 0 1 2 2 0 1
        mkedge side1 arch1
        polyline side2 2 2 0 0 2 0
        bsplinecurve arch2 3 3 0 4 .5 2 1 4 0 2 0 1 -.8 1.8 0 1 -.1 1.3 0 1 -.8 .7 0 1 -.8 .2 0 1 0 0 0 1
        mkedge side3 arch2
        wire outline side0 side1 side2 side3
        mkplane profile outline
    }
    uplevel 1 [list prism $name profile 0 0 $depth]
    uplevel 1 [list ttranslate $name $x $y $z]
}
proc polynomial_relief_crossings {} {
    box base 14 12 3
    box raised 7 0 3 7 12 1.5
    bfuse host base raised
    unifysamedom host host
    # A through slot crossing the material on both stations must not be
    # swallowed by the shallow feature's extrusion-core candidate.
    box slot 5.5 4 0 3 3 4.5
    bcut host host slot
    double_arch_tool tool 2 1 2.99 .01
    bcut body host tool
    double_arch_tool tool 2 8 3 .01
    bfuse body body tool
    double_arch_tool tool 10 5 4.49 .01
    bcut body body tool
    unifysamedom body body
    export_fixture synthetic_polynomial_relief_crossings body
    encode_spline_strips synthetic_polynomial_relief_crossings.step 6
}

# Two opposing tangent bends at a 3:4 slope, unequal bend radii,
# and a transverse beveled terminal. The three planar material
# spans have their own thickness cap pairs, while the full width
# pair spans the entire S-profile.
proc offset_strap_tip {} {
    set angle_pi [expr {acos(-1)}]
    set angle [expr {atan2(.6,.8)}]
    set left0 [expr {-$angle_pi/2}]
    set left1 [expr {$angle-$angle_pi/2}]
    set right0 [expr {$angle_pi/2}]
    set right1 [expr {$angle+$angle_pi/2}]
    foreach {side r1 r2 start_y end_y} {inside 1.25 1.5 .25 2.3 outside 1.75 1.0 -.25 1.8} {
        polyline ${side}_start 0 $start_y 0 3.2 $start_y 0
        circle c1 3.2 1.5 0 0 0 1 1 0 0 $r1
        mkedge ${side}_arc1 c1 $left0 $left1
        polyline ${side}_slope [expr {3.2+.6*$r1}] [expr {1.5-.8*$r1}] 0 [expr {6.85-.6*$r2}] [expr {.8+.8*$r2}] 0
        circle c2 6.85 .8 0 0 0 1 1 0 0 $r2
        mkedge ${side}_arc2 c2 $right0 $right1
        polyline ${side}_end 6.85 $end_y 0 8.45 $end_y 0
    }
    polyline first_cap 0 -.25 0 0 .25 0
    polyline last_cap 8.45 1.8 0 8.45 2.3 0
    wire profile inside_start inside_arc1 inside_slope inside_arc2 inside_end last_cap outside_end outside_arc2 outside_slope outside_arc1 outside_start first_cap
    mkplane f profile
    prism strap f 0 0 .9
    polyline nose_wire 8.45 1.8 0 8.8 1.8 .3 8.8 1.8 .6 8.45 1.8 .9 8.45 1.8 0
    mkplane nose_face nose_wire
    prism nose nose_face 0 .5 0
    bfuse body strap nose
    unifysamedom body body
    export_fixture synthetic_offset_strap_tip body
    encode_3d_carriers synthetic_offset_strap_tip.step
}

# A drafted four-sided host. The side rails are not perpendicular to
# the lower cap, so their inverse endpoints require actual three-plane
# intersections rather than an axial midpoint of the tangent contacts.
# The eight rolling-ball rails meet four spherical top junctions.
proc drafted_round_reliefs {} {
    planar_station_solid host [rectangular_stations {{10 7 0} {9.5 6.5 4}}]
    set selected {}
    foreach edge [explode host E] {
        bounding $edge -optimal -noTriangulation -save xmin ymin zmin xmax ymax zmax
        if {[dval zmax]>1e-6} {lappend selected $edge}
    }
    if {[llength $selected]!=8} {error "expected four upper rails and four drafted side rails"}
    compound {*}$selected rails
    fillet body host .35 rails
    # Five independently modeled nonconvex planar tools, with distinct
    # depths and alternating locations on the surviving upper cap.
    for {set i 0} {$i<5} {incr i} {
        set depth [expr {.12+.04*$i}]
        polyline profile 0 0 0 2 0 0 2 .55 0 .7 .55 0 .7 1.7 0 0 1.7 0 0 0 0
        mkplane f profile
        prism tool f 0 0 $depth
        ttranslate tool [expr {-8+3.1*$i}] [expr {-2+($i%2)*3}] [expr {4-$depth}]
        bcut body body tool
    }
    unifysamedom body body
    set name synthetic_drafted_round_reliefs
    export_fixture $name body
    set path $name.step
    lassign [read_authored_step $path] text records
    prune_chart_curves records

    # All four convex spherical junctions have one triangular outer
    # wire. Give them a deliberately unsafe azimuth reference (downward
    # while the material triangle is on the upper side of its sphere).
    # No 3-D trim edge, sphere center or radius is changed.
    set next [lindex [lsort -integer [dict keys $records]] end]
    set axis [push_authored_record records next "DIRECTION('',(1.,0.,0.))"]
    set reference [push_authored_record records next "DIRECTION('',(0.,0.,-1.))"]
    set count 0
    dict for {id record} $records {
        if {![string match "ADVANCED_FACE(*" $record]} {continue}
        set refs [record_refs $record]
        set surface [lindex $refs end]
        if {![regexp {^SPHERICAL_SURFACE\('',#([0-9]+),([^,]+)\)$} [dict get $records $surface] -> placement radius]} {continue}
        if {[llength $refs]!=2} {error "expected one spherical triangular outer wire"}
        set bound [lindex $refs 0]
        set bound_record [dict get $records $bound]
        if {![regsub {^FACE_BOUND\(} $bound_record {FACE_OUTER_BOUND(} bound_record]} {
            error "unexpected authored spherical bound"
        }
        dict set records $bound $bound_record
        set center [lindex [record_refs [dict get $records $placement]] 0]
        set chart [push_authored_record records next "AXIS2_PLACEMENT_3D('',#$center,#$axis,#$reference)"]
        dict set records $surface "SPHERICAL_SURFACE('',#$chart,$radius)"
        incr count
    }
    if {$count!=4} {error "expected four authored spherical junctions"}
    write_authored_step $path $text $records
}

# A 45-degree annular strip with a semi-cylindrical notch through the
# coaxial curved surfaces. Two distinct open regular intersection
# branches terminate on the flat diametral face. No periodic seams.
proc annular_channel_end {} {
    set angle_pi [expr {acos(-1)}]
    set angle0 [expr {$angle_pi/2}]
    set angle1 [expr {3*$angle_pi/4}]
    circle inner 0 0 0 1 0 0 0 1 0 2
    circle outer 0 0 0 1 0 0 0 1 0 3
    mkedge inner_arc inner $angle0 $angle1
    mkedge outer_arc outer $angle0 $angle1
    polyline near 0 0 2 0 0 3
    polyline far 0 [expr {2*cos($angle1)}] [expr {2*sin($angle1)}] 0 [expr {3*cos($angle1)}] [expr {3*sin($angle1)}]
    wire profile near outer_arc far inner_arc
    mkplane f profile
    prism host f 6 0 0
    pcylinder cutter .6 5 180
    trotate cutter 0 0 0 0 0 1 180
    ttranslate cutter 3 0 0
    bcut body host cutter
    unifysamedom body body
    export_fixture synthetic_annular_channel_end body
    set path synthetic_annular_channel_end.step
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    mark_authored_polygon_outer_bounds records
    write_authored_step $path $text $records
}

# A constant-thickness strip with a vertical leg, a quarter-circle
# transition and a clipped arc end. The same sketch authors a finite
# empty interval in the interior of a wider material extrusion.
proc bent_channel_band {name start_z end_y width} {
    set angle_pi [expr {acos(-1)}]
    set points {}
    foreach radius {2 3} {
        set angle_end [expr {acos($end_y/$radius)}]
        uplevel 1 [list circle c_$radius 0 0 0 1 0 0 0 1 0 $radius]
        uplevel 1 [list mkedge arc_$radius c_$radius $angle_end $angle_pi]
        uplevel 1 [list polyline leg_$radius 0 -$radius $start_z 0 -$radius 0]
        lappend points [expr {sqrt($radius*$radius-$end_y*$end_y)}]
    }
    lassign $points inner_z outer_z
    uplevel 1 [list polyline terminal 0 $end_y $inner_z 0 $end_y $outer_z]
    uplevel 1 [list polyline bottom 0 -2 $start_z 0 -3 $start_z]
    uplevel 1 {wire band_wire leg_2 arc_2 terminal arc_3 leg_3 bottom}
    uplevel 1 {mkplane band_face band_wire}
    uplevel 1 [list prism $name band_face $width 0 0]
}

# The 1.2 mm void has one planar-bounded rounded end and one round end
# clipped by the actual coaxial inner and outer host cylinders.
proc cut_rounded_channel {name host} {
    uplevel 1 {
        bent_channel_band void -3 -1.0 1.2
        ttranslate void 2.4 0 0
    }
    uplevel 1 [list bcut $name $host void]
    uplevel 1 {
        pcylinder top_round .6 5 180
        ttranslate top_round 3 -1 0
        pcylinder lower_round .6 1.4 180
        trotate lower_round 0 0 0 0 0 1 180
        trotate lower_round 0 0 0 1 0 0 90
        ttranslate lower_round 3 -1.8 -3
    }
    uplevel 1 [list bcut $name $name top_round]
    uplevel 1 [list bcut $name $name lower_round]
    uplevel 1 [list unifysamedom $name $name]
}

proc terminal_channel_lobe {name} {
    uplevel 1 [list planar_station_solid $name {
        {{.8 -3 -5} {5.2 -3 -5} {5.2 -2 -5} {.8 -2 -5}}
        {{.8 -3 -5.6} {5.2 -3 -5.6} {5.2 -2 -5.6} {.8 -2 -5.6}}
        {{1.1 -2.94 -6.2} {4.9 -2.94 -6.2} {4.9 -2.06 -6.2} {1.1 -2.06 -6.2}}
        {{1.7 -2.8 -6.8} {4.3 -2.8 -6.8} {4.3 -2.2 -6.8} {1.7 -2.2 -6.8}}
    }]
}

proc mixed_channel_solids {} {
    bent_channel_band base -5 -.2 6
    cut_rounded_channel rounded base
    export_fixture synthetic_rounded_channel rounded
    encode_3d_carriers synthetic_rounded_channel.step

    # A multistage terminal loft is independently witnessed by twelve
    # planar walls, rather than a sampled or exporter-dependent lobe.
    terminal_channel_lobe lobe
    bfuse body base lobe
    unifysamedom body body
    export_fixture synthetic_four_station_lobe body
    encode_3d_carriers synthetic_four_station_lobe.step

    # A different four-station loft contacts the interior of the lower
    # carrier. This leaves an independently identifiable complete host
    # interface in the rounded-channel assembly.
    planar_station_solid lobe {
        {{.8 -2.95 -5} {5.2 -2.95 -5} {5.2 -2.05 -5} {.8 -2.05 -5}}
        {{1 -2.9 -5.4} {5 -2.9 -5.4} {5 -2.1 -5.4} {1 -2.1 -5.4}}
        {{1.1 -2.84 -6.2} {4.9 -2.84 -6.2} {4.9 -2.16 -6.2} {1.1 -2.16 -6.2}}
        {{1.7 -2.75 -6.8} {4.3 -2.75 -6.8} {4.3 -2.25 -6.8} {1.7 -2.25 -6.8}}
    }
    bfuse body rounded lobe
    unifysamedom body body
    export_fixture synthetic_rounded_channel_lobe body
    encode_3d_carriers synthetic_rounded_channel_lobe.step

    # Independent reference cutters, clipped by the original host.
    bcommon upper_cutter base top_round
    bcommon lower_cutter base lower_round
    export_fixture synthetic_coaxial_round_cutter upper_cutter
    encode_3d_carriers synthetic_coaxial_round_cutter.step
    export_fixture synthetic_planar_round_cutter lower_cutter
    encode_3d_carriers synthetic_planar_round_cutter.step
}

# Explicitly partition the planar-bounded rounded end into two
# quarter cylinders. Keep their genuine shared generator, rather
# than simplifying it away during same-domain normalization.
proc partitioned_rounded_channel {} {
    bent_channel_band base -5 -.2 6
    bent_channel_band void -3 -1.0 1.2
    ttranslate void 2.4 0 0
    bcut body base void
    pcylinder top_round .6 5 180
    ttranslate top_round 3 -1 0
    bcut body body top_round
    unifysamedom body body
    foreach angle {180 270} {
        pcylinder quarter .6 1.4 90
        trotate quarter 0 0 0 0 0 1 $angle
        trotate quarter 0 0 0 1 0 0 90
        ttranslate quarter 3 -1.8 -3
        bcut body body quarter
    }
    export_fixture synthetic_partitioned_rounded_channel body
    encode_3d_carriers synthetic_partitioned_rounded_channel.step
}

# Encode a finite elliptic arc as its exact rational quadratic, retaining
# the original STEP vertices and EDGE_CURVE orientation. This is a
# mathematical reparameterization, not a sampled approximation.
proc authored_xyz_record {record} {
    if {![regexp {^(?:CARTESIAN_POINT|DIRECTION)\('',\(([^,]+),([^,]+),([^,]+)\)\)$} $record -> x y z]} {
        error "expected authored 3-D vector"
    }
    return [list $x $y $z]
}

proc authored_dot {a b} {
    lassign $a x y z
    lassign $b u v w
    return [expr {$x*$u+$y*$v+$z*$w}]
}

proc authored_unit {v} {
    set n [expr {sqrt([authored_dot $v $v])}]
    if {$n==0} {error "zero authored direction"}
    return [lmap c $v {expr {$c/$n}}]
}

proc encode_short_elliptic_arcs {path expected_count} {
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    set next [lindex [lsort -integer [dict keys $records]] end]
    set tau [expr {2*acos(-1)}]
    set count 0
    dict for {edge record} $records {
        if {![regexp {^EDGE_CURVE\('',#([0-9]+),#([0-9]+),#([0-9]+),\.([TF])\.\)$} $record -> start end curve sense]} {continue}
        if {![regexp {^ELLIPSE\('',#([0-9]+),([^,]+),([^,]+)\)$} [dict get $records $curve] -> placement major minor]} {continue}
        lassign [lmap rec [authored_frame $records $placement] {authored_xyz_record $rec}] center axis u
        set axis [authored_unit $axis]
        set u [authored_unit $u]
        lassign $axis ax ay az
        lassign $u ux uy uz
        if {abs([authored_dot $axis $u])>1e-10} {error "nonorthogonal authored ellipse chart"}
        set v [authored_unit [list [expr {$ay*$uz-$az*$uy}] [expr {$az*$ux-$ax*$uz}] [expr {$ax*$uy-$ay*$ux}]]]
        set endpoints [list [authored_vertex_xyz $records $start] [authored_vertex_xyz $records $end]]
        if {$sense eq "F"} {set endpoints [lreverse $endpoints]}
        set angles {}
        foreach point $endpoints {
            set delta [lmap p $point c $center {expr {$p-$c}}]
            set t [expr {atan2([authored_dot $delta $v]/$minor,[authored_dot $delta $u]/$major)}]
            foreach p $point c $center x $u y $v {
                if {abs($p-($c+$major*cos($t)*$x+$minor*sin($t)*$y))>1e-10} {error "ellipse endpoint not on authored carrier"}
            }
            lappend angles $t
        }
        lassign $angles first last
        set sweep [expr {fmod($last-$first+$tau,$tau)}]
        if {$sweep<=0 || $sweep>=$tau/4} {error "expected a short authored ellipse arc"}
        set weight [expr {cos($sweep/2)}]
        set mid [expr {$first+$sweep/2}]
        set control [lmap c $center x $u y $v {expr {$c+($major*cos($mid)*$x+$minor*sin($mid)*$y)/$weight}}]
        set ids {}
        foreach point [list [lindex $endpoints 0] $control [lindex $endpoints 1]] {
            set coords [join [lmap c $point {format %.17E $c}] ,]
            lappend ids "#[push_authored_record records next "CARTESIAN_POINT('',($coords))"]"
        }
        set weight [format %.17E $weight]
        dict set records $curve "( BOUNDED_CURVE() B_SPLINE_CURVE(2,([join $ids ,]),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,$weight,1.)) REPRESENTATION_ITEM('') )"
        incr count
    }
    if {$count!=$expected_count} {error "unexpected authored elliptic arc count"}
    write_authored_step $path $text $records
}

# A tapered continuation of the annular band, with exact tangent
# transition and independent trapezoidal side planes. Four short
# ellipse edges are represented as equivalent rational quadratics.
proc tapered_channel_lip {} {
    bent_channel_band base -5 -.2 6
    set angle_pi [expr {acos(-1)}]
    set points {}
    foreach radius {2 3} {
        set angle_end [expr {acos(-.3/$radius)}]
        circle c_$radius 0 0 0 1 0 0 0 1 0 $radius
        mkedge lip_arc_$radius c_$radius [expr {$angle_pi/2}] $angle_end
        polyline lip_flat_$radius 0 0 $radius 0 2.2 $radius
        lappend points [expr {sqrt($radius*$radius-.3*.3)}]
    }
    lassign $points inner_z outer_z
    polyline lip_back 0 -.3 $inner_z 0 -.3 $outer_z
    polyline lip_front 0 2.2 2 0 2.2 3
    wire lip_wire lip_arc_2 lip_flat_2 lip_front lip_flat_3 lip_arc_3 lip_back
    mkplane lip_face lip_wire
    prism lip_band lip_face 6 0 0
    polyline taper_wire 0 -.2 1 6 -.2 1 5.2 2 1 .8 2 1 0 -.2 1
    mkplane taper_face taper_wire
    prism taper taper_face 0 0 3
    bcommon lip lip_band taper
    bfuse body base lip
    unifysamedom body body
    export_fixture synthetic_tapered_lip_host body
    encode_short_elliptic_arcs synthetic_tapered_lip_host.step 4
    export_fixture synthetic_tapered_lip lip
    encode_short_elliptic_arcs synthetic_tapered_lip.step 4

    # Combine the independently modeled terminal loft and the lip.
    terminal_channel_lobe lobe
    bfuse body body lobe
    unifysamedom body body
    export_fixture synthetic_lobe_lip_host body
    encode_short_elliptic_arcs synthetic_lobe_lip_host.step 4
}

# Unequal oblique perimeter rails on a trapezoidal prism, with one
# connected twelve-edge round network and eight spherical junctions.
# The exact cubic recess has an independently witnessed carrier.
proc oblique_round_relief {} {
    polyline outline 0 0 0 10 0 0 9 8 0 2 8 0 0 0 0
    mkplane f outline
    prism host f 0 0 3
    compound {*}[explode host E] rails
    fillet rounded host .45 rails
    spline_relief_tool tool 3 3 2.8 .2
    bcut body rounded tool
    unifysamedom body body
    export_fixture synthetic_oblique_round_relief body
    encode_3d_carriers synthetic_oblique_round_relief.step
}

# Encode a finite hyperbola as an exact rational quadratic, elevated
# homogeneously to a cubic. Its true endpoints and orientation are retained.
# This supplies an independent cubic basis for deliberate precision defects.
proc encode_hyperbolic_cubics {path expected_count} {
    lassign [read_authored_step $path] text records
    prune_chart_curves records
    set next [lindex [lsort -integer [dict keys $records]] end]
    set count 0
    dict for {edge record} $records {
        if {![regexp {^EDGE_CURVE\('',#([0-9]+),#([0-9]+),#([0-9]+),\.([TF])\.\)$} $record -> start end curve sense]} {continue}
        if {![regexp {^HYPERBOLA\('',#([0-9]+),([^,]+),([^,]+)\)$} [dict get $records $curve] -> placement major minor]} {continue}
        lassign [lmap rec [authored_frame $records $placement] {authored_xyz_record $rec}] center axis u
        set axis [authored_unit $axis]
        set u [authored_unit $u]
        lassign $axis ax ay az
        lassign $u ux uy uz
        if {abs([authored_dot $axis $u])>1e-10} {error "nonorthogonal authored hyperbola chart"}
        set v [authored_unit [list [expr {$ay*$uz-$az*$uy}] [expr {$az*$ux-$ax*$uz}] [expr {$ax*$uy-$ay*$ux}]]]
        set endpoints [list [authored_vertex_xyz $records $start] [authored_vertex_xyz $records $end]]
        if {$sense eq "F"} {set endpoints [lreverse $endpoints]}
        set parameters {}
        foreach point $endpoints {
            set delta [lmap p $point c $center {expr {$p-$c}}]
            set arg [expr {[authored_dot $delta $v]/$minor}]
            set t [expr {log($arg+sqrt(1+$arg*$arg))}]
            foreach p $point c $center x $u y $v {
                if {abs($p-($c+$major*cosh($t)*$x+$minor*sinh($t)*$y))>1e-10} {error "hyperbola endpoint not on authored branch"}
            }
            lappend parameters $t
        }
        lassign $parameters first last
        if {$last<=$first} {error "expected increasing authored hyperbola basis trim"}
        set weight [expr {cosh(($last-$first)/2)}]
        set mid [expr {($last+$first)/2}]
        set control [lmap c $center x $u y $v {expr {$c+($major*cosh($mid)*$x+$minor*sinh($mid)*$y)/$weight}}]
        lassign $endpoints p0 p3
        set q1 [lmap p $p0 q $control {expr {($p+2*$weight*$q)/(1+2*$weight)}}]
        set q2 [lmap p $p3 q $control {expr {($p+2*$weight*$q)/(1+2*$weight)}}]
        set ids {}
        foreach point [list $p0 $q1 $q2 $p3] {
            set coords [join [lmap c $point {format %.17E $c}] ,]
            lappend ids "#[push_authored_record records next "CARTESIAN_POINT('',($coords))"]"
        }
        set elevated [format %.17E [expr {(1+2*$weight)/3}]]
        dict set records $curve "( BOUNDED_CURVE() B_SPLINE_CURVE(3,([join $ids ,]),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((4,4),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,$elevated,$elevated,1.)) REPRESENTATION_ITEM('') )"
        incr count
    }
    if {$count!=$expected_count} {error "unexpected authored hyperbola count"}
    write_authored_step $path $text $records
}

# A blind, internally and externally tapered rotational host with a
# finite half-width slot, cut independently from a meridian sketch.
# Four conical stations meet each slot plane in true hyperbolic arcs.
proc radial_slot {} {
    polyline profile 0 0 0 1.5 0 0 2 0 .5 2 0 2 2.5 0 3 2.5 0 5 2 0 6 1.1 0 6 .8 0 5.7 .8 0 2.2 0 0 1.8 0 0 0
    mkplane f profile
    revol host f 0 0 0 0 0 1 360
    box cutter 0 -.35 1.4 4 .7 5
    bcut body host cutter
    unifysamedom body body
    export_fixture synthetic_radial_slot body
    encode_hyperbolic_cubics synthetic_radial_slot.step 8
}

# An independently authored stepped hollow turning. Two unequal conical
# chamfers and a toroidal shoulder fillet, with actual half-ring seams
# retained by fusing separate semicircular revolutions. The open sector
# uses the same meridian with independent radial closure faces.
proc split_and_open_rings {} {
    polyline a 2 0 0 3.75 0 0 4 0 .25 4 0 1.75
    circle round 3.75 0 1.75 0 -1 0 1 0 0 .25
    mkedge arc round 0 [expr {acos(-1)/2}]
    polyline b 3.75 0 2 3.2 0 2 3.2 0 4.65 2.85 0 5 2 0 5 2 0 0
    wire profile a arc b
    mkplane f profile
    revol half f 0 0 0 0 0 1 180
    copy half other
    trotate other 0 0 0 0 0 1 180
    bfuse body half other
    export_fixture synthetic_multi_split_rings body
    revol sector f 0 0 0 0 0 1 120
    export_fixture synthetic_multi_open_rings sector
}

# Independently rounded annulus with two unequal toroidal shoulders.
# An open radial slot intersects both shoulders on both side planes.
proc torus_slot {} {
    polyline bottom 2 0 0 3.75 0 0
    circle c0 3.75 0 .25 0 -1 0 1 0 0 .25
    mkedge lower c0 [expr {-acos(-1)/2}] 0
    polyline wall 4 0 .25 4 0 3.65
    circle c1 3.65 0 3.65 0 -1 0 1 0 0 .35
    mkedge upper c1 0 [expr {acos(-1)/2}]
    polyline rest 3.65 0 4 2 0 4 2 0 0
    wire profile bottom lower wall upper rest
    mkplane f profile
    revol host f 0 0 0 0 0 1 360
    box cutter 1.5 -.4 -1 4 .8 6
    bcut body host cutter
    unifysamedom body body
    export_fixture synthetic_torus_slot body
    encode_3d_carriers synthetic_torus_slot.step
}


# A six-sided screw cutter independently built from the rational
# quadratic motion equations. It is not a native sweep replay.
proc rational_screw_tool {} {
    set section {{3.5 5.2} {2.8 5.4} {2.8 5.6} {3.5 5.8} {3.65 5.8} {3.65 5.2}}
    set spans 18
    set angle [expr {-2.25*2*acos(-1)}]
    set travel -2.25
    set weight [expr {cos($angle/(2*$spans))}]
    set vknots {}
    for {set i 0} {$i<=$spans} {incr i} {
        lappend vknots $i [expr {$i==0 || $i==$spans ? 3 : 2}]
    }
    set faces {}
    for {set side 0} {$side<[llength $section]} {incr side} {
        set poles {}
        for {set i 0} {$i<=2*$spans} {incr i} {
            set t [expr {double($i)/(2*$spans)}]
            set theta [expr {$angle*$t}]
            set w [expr {$i%2 ? $weight : 1.}]
            foreach endpoint [list [lindex $section $side] [lindex $section [expr {($side+1)%[llength $section]}]]] {
                lassign $endpoint radius station
                lappend poles [expr {$radius*cos($theta)/$w}] [expr {$radius*sin($theta)/$w}] [expr {$station+$travel*$t}] $w
            }
        }
        bsplinesurf s$side 1 2 0 2 1 2 2 [expr {$spans+1}] {*}$vknots {*}$poles
        mkface f$side s$side
        lappend faces f$side
    }
    foreach {label t} {start 0 end 1} {
        set coords {}
        foreach pair [concat $section [list [lindex $section 0]]] {
            lassign $pair r z
            lappend coords [expr {$r*cos($angle*$t)}] [expr {$r*sin($angle*$t)}] [expr {$z+$travel*$t}]
        }
        polyline w$label {*}$coords
        mkplane f$label w$label
        lappend faces f$label
    }
    sewing sewn 1.e-7 {*}$faces
    ssolid sewn tool
    solidorientation tool
    export_fixture synthetic_screw_tool tool
    encode_3d_carriers synthetic_screw_tool.step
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
    coupled_rounds
    spherical_rounds
    spline_reliefs
    batched_spline_reliefs
    periodic_rails
    coupled_headers
    tapered_reliefs
    batched_tapered_reliefs
    bent_material_solids
    relief_host_variants
    turning_spline_relief
    orthogonal_material_solids
    formed_sheet_solids
    partial_cap_ruled_ends
    hooked_tube
    split_spherical_reliefs
    major_cap_relief
    healing_witness::remote_half_cones
    healing_witness::extrusion_coupon 0
    healing_witness::extrusion_coupon 1
    large_stepped_reliefs
    contracting_chamfer
    mixed_carrier_chamfers
    nested_cubic_reliefs
    partitioned_spline_reliefs
    tapered_relief_array
    polynomial_relief_crossings
    offset_strap_tip
    drafted_round_reliefs
    annular_channel_end
    mixed_channel_solids
    partitioned_rounded_channel
    tapered_channel_lip
    oblique_round_relief
    radial_slot
    split_and_open_rings
    torus_slot
    rational_screw_tool
    lanced_tab::author synthetic_lanced_tab.step
} reason]} {
    puts stderr "Synthetic fixture generation failed: $reason"
    exit 1
}
exit 0
