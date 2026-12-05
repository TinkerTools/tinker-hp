
proc calc_colvar_forces { ts } {
  #  puts "Running calc_colvar_forces at timestep $ts"
  set PI [expr atan(1.)*4.]
  set k 5
  set delta 20.0
  set nd 1
  set ne 0

  set l [cv colvar l value]
  set l1 [expr 2.0*($l-0.5)]
  set dmin [expr $delta/2.0 * (1-cos(2*$PI*$l1))]

  set d [cv colvar d1 value]
  if { $d < $dmin } {
    set Fd [expr -$k*($d - $dmin)]
    cv colvar d1 addforce $Fd 
    set Fl [expr - $Fd * $delta * $PI * sin(2.*$PI*$l1)*2.]
#    cv colvar l   addforce [expr - $Fd * $delta * $PI * sin(2.*$PI*$l1)*2.]
    cv colvar l   addforce $Fl
    # incompatible with subtractAppliedForce if doing ABF on lambda
     puts "Running calc_colvar_forces at timestep $ts, dmin $dmin, d $d, l $l"
     puts "Running calc_colvar_forces at timestep $ts, Fd $Fd, Fl $Fl"
    
    cv addenergy [expr $k / 2.0 * ($d-$dmin) * ($d-$dmin)]
  }
}

