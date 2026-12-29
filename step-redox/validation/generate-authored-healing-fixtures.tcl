# Independent deterministic STEP controls for source-edge healing. Source
# from generate-synthetic-fixtures.tcl; no native compiler or solver needed.

# Re-evaluate the independent split-sphere model at a major-cap station.
# The substrate and its other two bosses are the original authored shape.
# Only the selected sphere, its two real meridians, shared rim, and pole
# change, so the edges still form two closed independent spherical faces.
proc major_cap_relief {} {
    set base synthetic_split_spherical_reliefs
    set name synthetic_major_cap_relief
    lassign [read_authored_step ${base}.step] text records
    set sphere_ids {}
    dict for {id record} $records {
        if {![string match "SPHERICAL_SURFACE(*" $record]} {continue}
        set placement [lindex [record_refs $record] 0]
        set center [lindex [record_refs [dict get $records $placement]] 0]
        if {[dict get $records $center] eq "CARTESIAN_POINT('',(3.,3.,2.64))"} {
            lappend sphere_ids $id
        }
    }
    if {[llength $sphere_ids]!=1} {error "expected one authored carrier at (3,3,2.64)"}
    set sphere [lindex $sphere_ids 0]
    set faces {}
    dict for {id record} $records {
        if {[string match "ADVANCED_FACE(*" $record] && [lindex [record_refs $record] end] eq $sphere} {
            lappend faces $id
        }
    }
    if {[llength $faces]!=2} {error "expected precisely two halves of one authored sphere"}
    set pending $faces
    set seen {}
    while {[llength $pending]} {
        set id [lindex $pending end]
        set pending [lrange $pending 0 end-1]
        if {[dict exists $seen $id]} {continue}
        dict set seen $id 1
        lappend pending {*}[record_refs [dict get $records $id]]
    }
    set point_map [dict create \
        "2.52,3.,3." "2.9,3.,3." "3.48,3.,3." "3.1,3.,3." \
        "3.,3.,2.64" "3.,3.,3.075" "3.,3.,3.24" "3.,3.,3.2" \
        "3.,3.,3." "3.,3.,3."]
    set changes {}
    foreach id [dict keys $seen] {
        set record [dict get $records $id]
        if {[regexp {^CARTESIAN_POINT\('',\(([^()]*)\)\)$} $record -> xyz]} {
            if {![dict exists $point_map $xyz]} {error "unexpected authored cap point: $xyz"}
            dict set records $id "CARTESIAN_POINT('',([dict get $point_map $xyz]))"
            dict incr changes point
        } elseif {[regexp {^(CIRCLE|SPHERICAL_SURFACE)\('',(#[0-9]+),(0\.6|0\.48)\)$} $record -> surface axis radius]} {
            set radius [expr {$radius==0.6 ? 0.125 : 0.1}]
            dict set records $id "${surface}('',${axis},$radius)"
            dict incr changes radius
        }
    }
    if {[dict get $changes point]!=8 || [dict get $changes radius]!=5} {
        error "unexpected number of authored points and radii: $changes"
    }
    # The chart poles lie in the two opposite material halves; neither lies
    # on the chart-independent meridian boundaries (which lie in y=3).
    set placement [lindex [record_refs [dict get $records $sphere]] 0]
    lassign [record_refs [dict get $records $placement]] center ignored reference
    set next [lindex [lsort -integer [dict keys $records]] end]
    set axis [push_authored_record records next "DIRECTION('',(0.,1.,0.))"]
    dict set records $placement "AXIS2_PLACEMENT_3D('',#$center,#$axis,#$reference)"
    set text [string map [list "FILE_NAME('$base'," "FILE_NAME('$name',"] $text]
    write_authored_step ${name}.step $text $records
}

# Two circular half-cones sharing physical meridians, with deliberately
# remote analytical cone reference circles. No supplier data or hidden pcurves.
namespace eval healing_witness {
    variable records
    variable next
    proc put {record} {
        variable records
        variable next
        return [push_authored_record records next $record]
    }
    proc point {x y z} { return [put "CARTESIAN_POINT('',($x,$y,$z))"] }
    proc direction {x y z} { return [put "DIRECTION('',($x,$y,$z))"] }
    proc place {p axis ref} { return [put "AXIS2_PLACEMENT_3D('',#$p,#$axis,#$ref)"] }
    proc vertex {x y z} {return [put "VERTEX_POINT('',#[point $x $y $z])"]}
    proc edge {a b curve} {return [put "EDGE_CURVE('',#$a,#$b,#$curve,.T.)"]}
    proc segment {a b ax ay az bx by bz} {
        set dx [expr {$bx-$ax}]; set dy [expr {$by-$ay}]; set dz [expr {$bz-$az}]
        set len [expr {sqrt($dx*$dx+$dy*$dy+$dz*$dz)}]
        set d [direction [expr {$dx/$len}] [expr {$dy/$len}] [expr {$dz/$len}]]
        set vec [put "VECTOR('',#$d,$len)"]
        return [edge $a $b [put "LINE('',#[point $ax $ay $az],#$vec)"]]
    }
    proc loop {outer edges} {
        set o {}
        foreach e $edges {
            set sense [expr {$e>0 ? ".T." : ".F."}]
            lappend o #[put "ORIENTED_EDGE('',*,*,#[expr {abs($e)}],$sense)"]
        }
        set loop [put "EDGE_LOOP('',([join $o ,]))"]
        set entity [expr {$outer ? "FACE_OUTER_BOUND" : "FACE_BOUND"}]
        return [put "${entity}('',#$loop,.T.)"]
    }
    proc face {label carrier edges {inner {}}} {
        set bounds [list #[loop 1 $edges]]
        if {[llength $inner]} {lappend bounds #[loop 0 $inner]}
        return [put "ADVANCED_FACE('$label',([join $bounds ,]),#$carrier,.T.)"]
    }
    proc ring {r z} {
        set a [vertex 0. $r $z]; set b [vertex 0. [expr {-$r}] $z]
        set pl [place [point 0. 0. $z] [direction 0. 0. 1.] [direction 0. 1. 0.]]
        set c [put "CIRCLE('',#$pl,$r)"]
        return [list $a $b [edge $a $b $c] [edge $b $a $c]]
    }
    # Reuse only the product, unit context and exchange header from the
    # independently authored template. Neither its B-rep nor any of its
    # geometry is copied. Reserve existing product representation item #15.
    proc fresh_template {start} {
        variable records; variable next
        lassign [read_authored_step synthetic_split_spherical_reliefs.step] text template
        set records {}; set todo {1 3}
        while {[llength $todo]} {
            set id [lindex $todo end]; set todo [lrange $todo 0 end-1]
            if {$id==15 || [dict exists $records $id]} {continue}
            set rec [dict get $template $id]
            dict set records $id $rec
            lappend todo {*}[record_refs $rec]
        }
        set next $start
        return $text
    }
    proc remote_half_cones {} {
        variable records
        variable next
        set base synthetic_split_spherical_reliefs
        set text [fresh_template 3000]
        set x [direction 1. 0. 0.]
        set z [direction 0. 0. 1.]; set minus_z [direction 0. 0. -1.]
        # Part 21 REAL requires an integral digit, even for values below one.
        set r0 0.5; set r1 0.35; set z0 0.3; set z1 9.8; set top 10.01
        lassign [ring $r0 $z0] a0 b0 l0 r0arc
        lassign [ring $r0 $z1] a1 b1 l1 r1arc
        lassign [ring $r1 $z1] a2 b2 l2 r2arc
        set lo [vertex 0. 0. 0.]; set hi [vertex 0. 0. $top]
        set la [segment $lo $a0 0. 0. 0. 0. $r0 $z0]
        set lb [segment $lo $b0 0. 0. 0. 0. [expr {-$r0}] $z0]
        set ca [segment $a0 $a1 0. $r0 $z0 0. $r0 $z1]
        set cb [segment $b0 $b1 0. [expr {-$r0}] $z0 0. [expr {-$r0}] $z1]
        set ua [segment $a2 $hi 0. $r1 $z1 0. 0. $top]
        set ub [segment $b2 $hi 0. [expr {-$r1}] $z1 0. 0. $top]
        # Both cones are represented at a station +2.4 mm along their axis
        # from their own apex. Their unit-length profile segments are positive
        # from that reference, never including the apex. All real trim limits
        # and both negative-X half turns are carried by the shared 3-D wires.
        set theta [expr {atan(5.0/3.0)}]
        set lower [put "CONICAL_SURFACE('',#[place [point 0. 0. 2.4] $z $x],4.,$theta)"]
        set upper [put "CONICAL_SURFACE('',#[place [point 0. 0. [expr {$top-2.4}]] $minus_z $x],4.,$theta)"]
        set cylinder [put "CYLINDRICAL_SURFACE('',#[place [point 0. 0. $z0] $z $x],$r0)"]
        set plane [put "PLANE('',#[place [point 0. 0. $z1] $z $x])"]
        set faces [list \
            [face lower_negative_x $lower [list $lb -$l0 -$la]] \
            [face lower_positive_x $lower [list $la -$r0arc -$lb]] \
            [face barrel_negative_x $cylinder [list $l0 $cb -$l1 -$ca]] \
            [face barrel_positive_x $cylinder [list $r0arc $ca -$r1arc -$cb]] \
            [face shoulder $plane [list $l1 $r1arc] [list -$r2arc -$l2]] \
            [face upper_negative_x $upper [list $l2 $ub -$ua]] \
            [face upper_positive_x $upper [list $r2arc $ua -$ub]]]
        set refs [lmap f $faces {format "#%s" $f}]
        set shell [put "CLOSED_SHELL('',([join $refs ,]))"]
        dict set records 15 "MANIFOLD_SOLID_BREP('biconical calibration part',#$shell)"
        set name synthetic_remote_half_cones
        set text [string map [list "FILE_NAME('$base'," "FILE_NAME('$name',"] $text]
        write_authored_step ${name}.step $text $records
    }
}

# Analytic rational extrusion/cylinder coupon. Define each span by
# t = tan(theta/2): X=R(1-t²)/(1+t²), Y=2Rt/(1+t²). Two profiles
# Z=c+kX give regular varying-height spline extrusions in +/- X.
# The same exact rational Bernstein controls independently define the
# 3-D boundary. Thus no tested solver is used to generate source.
namespace eval healing_witness {
    proc coupon_coords {a b k z side radius} {
        set w [expr {1.0+$a*$b}]
        set x [expr {$radius*(1.-$a*$b)/$w}]
        return [list [expr {$side*$x}] [expr {$radius*($a+$b)/$w}] [expr {$z+$k*$x}] $w]
    }
    proc coupon_spline {a b k z side radius displaced} {
        set pts {}; set weights {}
        foreach ab [list [list $a $a] [list $a $b] [list $b $b]] {
            lassign $ab lo hi
            lassign [coupon_coords $lo $hi $k $z $side $radius] x y zz w
            # Keep both curve ends coincident with their source vertices.
            # Only the middle control exceeds 100 nm at the true curve.
            if {$displaced} {set x [expr {$x+$side*($lo==$hi ? 3.26e-8 : 0.0004)}]}
            lappend pts #[point $x $y $zz]; lappend weights $w
        }
        return [put "( BOUNDED_CURVE() B_SPLINE_CURVE(2,([join $pts ,]),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(([join $weights ,])) REPRESENTATION_ITEM('') )"]
    }
    proc extrusion_coupon {displaced} {
        variable records; variable next
        set base synthetic_split_spherical_reliefs
        set text [fresh_template 4000]
        set r 3.; set ts [list [expr {-1./3}] [expr {-1./6}] 0. [expr {1./6}] [expr {1./3}]]
        set dx [direction 1. 0. 0.]; set dz [direction 0. 0. 1.]
        set vec [put "VECTOR('',#$dx,1.)"]
        set cylinder [put "CYLINDRICAL_SURFACE('',#[place [point 0. 0. 0.] $dz $dx],$r)"]
        # Twenty shared vertices, independent of the source edge control nets.
        for {set i 0} {$i<=4} {incr i} {
            set t [lindex $ts $i]
            foreach {layer k z0} {bottom .15 .5 top .35 2.2} {
                foreach s {-1 1} {
                    lassign [coupon_coords $t $t $k $z0 $s $r] x y z ignored
                    if {$displaced} {set x [expr {$x+$s*3.26e-8}]}
                    set xyz($layer,$s,$i) [list $x $y $z]
                    set v($layer,$s,$i) [vertex $x $y $z]
                }
                set cross($layer,$i) [segment $v($layer,-1,$i) $v($layer,1,$i) {*}$xyz($layer,-1,$i) {*}$xyz($layer,1,$i)]
            }
            foreach s {-1 1} {
                set upright($s,$i) [segment $v(bottom,$s,$i) $v(top,$s,$i) {*}$xyz(bottom,$s,$i) {*}$xyz(top,$s,$i)]
            }
        }
        set faces {}; set cases {}
        for {set i 0} {$i<4} {incr i} {
            set j [expr {$i+1}]; set a [lindex $ts $i]; set b [lindex $ts $j]
            foreach {layer k z0} {bottom .15 .5 top .35 2.2} {
                set profile [coupon_spline $a $b $k $z0 0 $r 0]
                set extr [put "SURFACE_OF_LINEAR_EXTRUSION('',#$profile,#$vec)"]
                foreach s {-1 1} {
                    set cv [coupon_spline $a $b $k $z0 $s $r $displaced]
                    set rail($layer,$s) [edge $v($layer,$s,$i) $v($layer,$s,$j) $cv]
                }
                set span [list $cross($layer,$i) $rail($layer,1) -$cross($layer,$j) -$rail($layer,-1)]
                if {$layer eq "bottom"} {set span [lmap e [lreverse $span] {expr {-$e}}]}
                set fid [face ${layer}_span_$i $extr $span]
                # Natural du is increasing y and dv is +x, so their cross
                # points down. Only the upper boundary is opposite this sense.
                if {$layer eq "top"} {dict set records $fid [string map {,.T.) ,.F.)} [dict get $records $fid]]}
                set surf_face($layer) $fid
                lappend faces $fid
            }
            foreach s {-1 1} {
                set span [list $rail(bottom,$s) $upright($s,$j) -$rail(top,$s) -$upright($s,$i)]
                if {$s==-1} {set span [lmap e [lreverse $span] {expr {-$e}}]}
                set cyl_face [face cylinder_${s}_span_$i $cylinder $span]
                lappend faces $cyl_face
                foreach layer {bottom top} {
                    lappend cases [list $rail($layer,$s) $surf_face($layer) $cyl_face]
                }
            }
        }
        foreach {i n} {0 -1. 4 1.} {
            lassign $xyz(bottom,-1,$i) x y z
            set plane [put "PLANE('',#[place [point 0. $y 0.] [direction 0. $n 0.] $dx])"]
            set span [list $cross(bottom,$i) $upright(1,$i) -$cross(top,$i) -$upright(-1,$i)]
            if {$i==4} {set span [lmap e [lreverse $span] {expr {-$e}}]}
            lappend faces [face end_$i $plane $span]
        }
        set shell [put "CLOSED_SHELL('',([join [lmap f $faces {format "#%s" $f}] ,]))"]
        dict set records 15 "MANIFOLD_SOLID_BREP('authored spline extrusion coupon',#$shell)"
        set name [expr {$displaced ? "synthetic_extrusion_cylinder_disagreement" : "synthetic_extrusion_cylinder_control"}]
        set text [string map [list "FILE_NAME('$base'," "FILE_NAME('$name',"] $text]
        write_authored_step ${name}.step $text $records
        return $cases
    }
}
