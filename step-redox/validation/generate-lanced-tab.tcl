# Explicit analytic topology for a zero-clearance lanced sheet.
# Unlike a Boolean union, this preserves the separately oriented slot wall
# and tab cap even where their physical domains coincide. All dimensions
# are independently authored. No imported geometry participates.
namespace eval lanced_tab {
    proc emit {record} {
        variable records
        lappend records $record
        return [llength $records]
    }
    proc refs {ids} {
        return "([join [lmap id $ids {format "#%d" $id}] ,])"
    }
    proc triple {xyz} {
        return "([join [lmap value $xyz {
            set number [format %.16g $value]
            if {![regexp {[.eE]} $number]} {append number .}
            set number
        }] ,])"
    }
    proc point {xyz} {return [emit "CARTESIAN_POINT('',[triple $xyz])"]}
    proc direction {xyz} {return [emit "DIRECTION('',[triple $xyz])"]}
    proc placement {p n x} {
        return [emit "AXIS2_PLACEMENT_3D('',#[point $p],#[direction $n],#[direction $x])"]
    }
    proc sub {a b} {return [lmap i $a j $b {expr {$i-$j}}]}
    proc dot {a b} {
        set sum 0.
        foreach i $a j $b {set sum [expr {$sum+$i*$j}]}
        return $sum
    }
    proc cross {a b} {
        lassign $a x y z
        lassign $b u v w
        return [list [expr {$y*$w-$z*$v}] [expr {$z*$u-$x*$w}] [expr {$x*$v-$y*$u}]]
    }
    proc unit {v} {
        set length [expr {sqrt([dot $v $v])}]
        return [lmap x $v {expr {$x/$length}}]
    }
    proc vertex {name xyz} {
        variable points
        variable vertices
        dict set points $name $xyz
        dict set vertices $name [emit "VERTEX_POINT('',#[point $xyz])"]
    }
    proc use_edge {a b face} {
        variable points
        variable vertices
        variable arcs
        variable edges
        variable incidence
        set key [lsort [list $a $b]]
        if {![dict exists $edges $key]} {
            if {[dict exists $arcs $key]} {
                lassign [dict get $arcs $key] start end curve
            } else {
                set start $a
                set end $b
                set p [dict get $points $a]
                set q [dict get $points $b]
                set vector [emit "VECTOR('',#[direction [unit [sub $q $p]]],1.)"]
                set curve [emit "LINE('',#[point $p],#$vector)"]
            }
            set edge [emit "EDGE_CURVE('',#[dict get $vertices $start],#[dict get $vertices $end],#$curve,.T.)"]
            dict set edges $key [list $edge $start $end]
        }
        lassign [dict get $edges $key] edge start end
        set forward [expr {$a eq $start && $b eq $end ? "T" : "F"}]
        dict lappend incidence $edge [list $face $forward]
        return [emit "ORIENTED_EDGE('',*,*,#$edge,.$forward.)"]
    }
    proc oriented_loop {names normal} {
        variable points
        set area {0. 0. 0.}
        foreach a $names b [concat [lrange $names 1 end] [lindex $names 0]] {
            set term [cross [dict get $points $a] [dict get $points $b]]
            set area [lmap i $area j $term {expr {$i+$j}}]
        }
        set signed [dot $area $normal]
        if {abs($signed)<1e-8} {error "degenerate authored face loop: $names"}
        return [expr {$signed>0 ? $names : [lreverse $names]}]
    }
    proc face {name loops normal {surface {}} {sense T}} {
        variable points
        variable faces
        if {$surface eq ""} {
            set p [dict get $points [lindex $loops 0 0]]
            set q [dict get $points [lindex $loops 0 1]]
            set surface [emit "PLANE('',#[placement $p $normal [unit [sub $q $p]]])"]
        }
        set bounds {}
        foreach loop $loops {
            set outward [expr {[llength $bounds]==0}]
            set loop [oriented_loop $loop [expr {$outward ? $normal : [lmap v $normal {expr {-$v}}]}]]
            set uses {}
            foreach a $loop b [concat [lrange $loop 1 end] [lindex $loop 0]] {
                lappend uses [use_edge $a $b $name]
            }
            set wire [emit "EDGE_LOOP('',[refs $uses])"]
            set kind [expr {$outward ? "FACE_OUTER_BOUND" : "FACE_BOUND"}]
            lappend bounds [emit "${kind}('',#$wire,.T.)"]
        }
        lappend faces [emit "ADVANCED_FACE('$name',[refs $bounds],#$surface,.$sense.)"]
    }
    proc author {path} {
        variable records {}
        variable points {}
        variable vertices {}
        variable arcs {}
        variable edges {}
        variable incidence {}
        variable faces {}
        # Plate [-2,6] x [0,1] x [-2,4]; slot [0,4] x [0,1] x [0,2].
        foreach i {0 1} {
            foreach j {0 1} {
                foreach k {0 1} {
                    vertex o$i$j$k [list [lindex {-2 6} $i] $j [lindex {-2 4} $k]]
                    vertex h$i$j$k [list [expr {4*$i}] $j [expr {2*$k}]]
                }
            }
        }
        # The tab is attached at x=0, then turned by atan2(3,4).
        # Two concentric radii 1 and 2, followed by 1.6 mm tangent arms.
        foreach j {0 1} {
            set radius [expr {2-$j}]
            set x [expr {.6*$radius}]
            set y [expr {2-.8*$radius}]
            foreach k {0 1} {
                set z [expr {2*$k}]
                vertex b$j$k [list $x $y $z]
                vertex t$j$k [list [expr {$x+1.28}] [expr {$y+.96}] $z]
                set circle [emit "CIRCLE('',#[placement [list 0 2 $z] {0 0 1} {0 -1 0}],$radius.)"]
                dict set arcs [lsort [list h0$j$k b$j$k]] [list h0$j$k b$j$k $circle]
            }
        }
        foreach j {0 1} {
            face "plate skin $j" [list [list o0${j}0 o1${j}0 o1${j}1 o0${j}1] [list h0${j}0 h1${j}0 h1${j}1 h0${j}1]] [list 0 [expr {2*$j-1}] 0]
        }
        foreach i {0 1} {
            face "outer x $i" [list [list o${i}00 o${i}10 o${i}11 o${i}01]] [list [expr {2*$i-1}] 0 0]
        }
        foreach k {0 1} {
            face "outer z $k" [list [list o00$k o10$k o11$k o01$k]] [list 0 0 [expr {2*$k-1}]]
            face "slot wall $k" [list [list h00$k h10$k h11$k h01$k]] [list 0 0 [expr {1-2*$k}]]
        }
        face "slot end" {{h100 h110 h111 h101}} {-1 0 0}
        foreach j {0 1} {
            set radius [expr {2-$j}]
            set normal [expr {$j==0 ? {.6 -.8 0} : {-.6 .8 0}}]
            set radial [expr {$j==0 ? {.3 -1 0} : {-.3 1 0}}]
            set cylinder [emit "CYLINDRICAL_SURFACE('',#[placement {0 2 0} {0 0 1} {0 -1 0}],$radius.)"]
            face "bend $j" [list [list h0${j}0 b${j}0 b${j}1 h0${j}1]] $radial $cylinder [expr {$j==0 ? "T" : "F"}]
            face "arm $j" [list [list b${j}0 t${j}0 t${j}1 b${j}1]] $normal
        }
        foreach k {0 1} {
            set normal [list 0 0 [expr {2*$k-1}]]
            face "bend cap $k" [list [list h00$k b0$k b1$k h01$k]] $normal
            face "arm cap $k" [list [list b0$k t0$k t1$k b1$k]] $normal
        }
        face "tab end" {{t00 t10 t11 t01}} {.8 .6 0}
        dict for {edge uses} $incidence {
            if {[llength $uses]!=2 || [lindex $uses 0 1] eq [lindex $uses 1 1]} {
                error "nonmanifold authored edge $edge: $uses"
            }
        }
        set shell [emit "CLOSED_SHELL('',[refs $faces])"]
        set solid [emit "MANIFOLD_SOLID_BREP('authored zero-clearance lanced tab',#$shell)"]
        set length [emit "(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))"]
        set angle [emit "(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))"]
        set steradian [emit "(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())"]
        set uncertainty [emit "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#$length,'distance_accuracy_value','')"]
        set context [emit "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#$uncertainty)) GLOBAL_UNIT_ASSIGNED_CONTEXT([refs [list $length $angle $steradian]]) REPRESENTATION_CONTEXT('',''))"]
        set axis [placement {0 0 0} {0 0 1} {1 0 0}]
        set rep [emit "ADVANCED_BREP_SHAPE_REPRESENTATION('',[refs [list $axis $solid]],#$context)"]
        set app [emit "APPLICATION_CONTEXT('core data for automotive mechanical design processes')"]
        emit "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#$app)"
        set pc [emit "PRODUCT_CONTEXT('',#$app,'mechanical')"]
        set prod [emit "PRODUCT('lanced tab','lanced tab','',(#$pc))"]
        set formation [emit "PRODUCT_DEFINITION_FORMATION('','',#$prod)"]
        set pdc [emit "PRODUCT_DEFINITION_CONTEXT('part definition',#$app,'design')"]
        set pd [emit "PRODUCT_DEFINITION('design','',#$formation,#$pdc)"]
        set pds [emit "PRODUCT_DEFINITION_SHAPE('','',#$pd)"]
        emit "SHAPE_DEFINITION_REPRESENTATION(#$pds,#$rep)"
        emit "PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#$prod))"
        set fp [open $path wb]
        puts $fp "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Independently authored lanced tab'),'2;1');\nFILE_NAME('synthetic_lanced_tab.step','2000-01-01T00:00:00',('codeandsolder'),('codeandsolder'),'authored','authored','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;"
        set id 0
        foreach record $records {
            puts $fp "#[incr id]=$record;"
        }
        puts $fp "ENDSEC;\nEND-ISO-10303-21;"
        close $fp
    }
}
