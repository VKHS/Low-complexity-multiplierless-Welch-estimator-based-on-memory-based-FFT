# Out-of-context synthesis, placement and routing of rtl/mbw_top.v with Vivado, and the
# utilisation, timing and power reports that the results page needs.
#
#   vivado -mode batch -source scripts/vivado_synth.tcl
#   vivado -mode batch -source scripts/vivado_synth.tcl -tclargs 16 0 xc7a35tcpg236-1 10
#
# Arguments: word length W, lane MODE (0 CCSSI paper, 1 CCSSI fine, 2 ordinary multiplication,
# 3 CORDIC), part, clock period in ns.
# Reports go to build/vivado_w<W>_<mode>/.  Carry the numbers to
# artifact/data/fpga_measured.json (see artifact/data/fpga_measured.template.json) and run
# python3 scripts/make_artifact.py --assemble; the red "pending" cells of the README and of
# the results page are then replaced by the measured values.
#
# The power report is vectorless (default switching activity) unless a SAIF file of a
# simulation is read with read_saif before report_power; say which in "config".

set W      [expr {[llength $argv] > 0 ? [lindex $argv 0] : 16}]
set MODE   [expr {[llength $argv] > 1 ? [lindex $argv 1] : 0}]
set PART   [expr {[llength $argv] > 2 ? [lindex $argv 2] : "xc7a35tcpg236-1"}]
set PERIOD [expr {[llength $argv] > 3 ? [lindex $argv 3] : 10.0}]

set root [file dirname [file dirname [file normalize [info script]]]]
set mode_name [lindex {paper fine mult cordic} $MODE]
set out [file join $root build vivado_w${W}_${mode_name}]
file mkdir $out

read_verilog [list [file join $root rtl mbw_top.v] [file join $root rtl mbw_lane.v] [file join $root rtl mbw_lane_mult.v] \
                  [file join $root rtl mbw_lane_cordic.v] [file join $root rtl mbw_ram.v]]
set_property include_dirs [list [file join $root rtl]] [current_fileset]
synth_design -top mbw_top -part $PART -mode out_of_context -generic W=$W -generic MODE=$MODE -generic LP=1
create_clock -name clk -period $PERIOD [get_ports clk]
set_input_delay 0 -clock clk [get_ports -filter {DIRECTION == IN && NAME != "clk"}]
set_output_delay 0 -clock clk [get_ports -filter {DIRECTION == OUT}]
report_utilization -file [file join $out utilization_synth.rpt]
opt_design
place_design
route_design
report_utilization -file [file join $out utilization.rpt]
report_utilization -hierarchical -file [file join $out utilization_hier.rpt]
report_timing_summary -file [file join $out timing.rpt]
report_power -file [file join $out power.rpt]
write_checkpoint -force [file join $out mbw_top_routed.dcp]

set wns [get_property SLACK [get_timing_paths -max_paths 1 -nworst 1 -setup]]
set fmax [expr {1000.0 / ($PERIOD - $wns)}]
puts "W = $W, lane $mode_name, $PART: WNS $wns ns at $PERIOD ns -> maximum clock about [format %.1f $fmax] MHz"
puts "reports in $out"
exit
