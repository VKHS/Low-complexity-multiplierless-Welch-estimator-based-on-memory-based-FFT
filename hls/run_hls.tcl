# Vitis HLS flow of the Welch estimator kernel: C simulation against the golden vectors,
# synthesis and IP export.
#
#   vitis_hls -f hls/run_hls.tcl                         # W = 16, paper's constants (MODE 0)
#   vitis_hls -f hls/run_hls.tcl -tclargs 12 1           # W = 12, fine constants
#   vitis_hls -f hls/run_hls.tcl -tclargs 16 0 xc7a35tcpg236-1 10
#   vitis_hls -f hls/run_hls.tcl -tclargs 16 2           # W = 16, ordinary multiplication (3: CORDIC)
#
# Arguments: word length W, lane (0 CCSSI paper, 1 CCSSI fine, 2 ordinary multiplication,
# 3 CORDIC), part, clock period in ns.
# The C simulation runs the vector set w16_paper_hann_k4 when W = 16 and MODE = 0, and
# otherwise the first set of vectors/manifest.json with the same W and MODE (if there is one);
# scripts/run_hls_csim.py runs every set with g++ and needs no HLS installation.

set W      [expr {[llength $argv] > 0 ? [lindex $argv 0] : 16}]
set MODE   [expr {[llength $argv] > 1 ? [lindex $argv 1] : 0}]
set PART   [expr {[llength $argv] > 2 ? [lindex $argv 2] : "xc7a35tcpg236-1"}]
set PERIOD [expr {[llength $argv] > 3 ? [lindex $argv 3] : 10}]

set here [file dirname [file normalize [info script]]]
set root [file dirname $here]
set mode_name [lindex {paper fine mult cordic} $MODE]

# vector set for the C simulation: name, window id, log2k from the manifest
set set_name ""
set win 1
set log2k 2
set fh [open [file join $root vectors manifest.json] r]
set manifest [read $fh]
close $fh
foreach {all name w mode win_id lk} [regexp -all -inline {"(w\d+_\w+)":\s*\{\s*"w":\s*(\d+),\s*"mode":\s*"(\w+)",\s*"mode_id":\s*\d+,\s*"window":\s*"\w+",\s*"window_id":\s*(\d+),\s*"log2k":\s*(\d+)} $manifest] {
    if {$w == $W && $mode eq $mode_name} {
        set set_name $name
        set win $win_id
        set log2k $lk
        break
    }
}

set cflags "-DMBW_W=$W -DMBW_MODE=$MODE -I$here/src"
open_project -reset [file join $root build hls_w${W}_${mode_name}]
set_top mbw_top
add_files [file join $here src mbw_top.cpp] -cflags $cflags
add_files -tb [file join $here tb tb_mbw.cpp] -cflags $cflags
open_solution -reset solution1 -flow_target vivado
set_part $PART
create_clock -period $PERIOD -name default

if {$set_name ne ""} {
    puts "C simulation with vectors/$set_name (window $win, log2k $log2k)"
    csim_design -argv "[file join $root vectors] $set_name $win $log2k"
} else {
    puts "no vector set with W = $W and the $mode_name constants: C simulation skipped"
}
csynth_design
export_design -format ip_catalog -rtl verilog
exit
