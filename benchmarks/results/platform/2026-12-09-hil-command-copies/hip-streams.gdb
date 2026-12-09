set confirm off
set pagination off
set breakpoint pending on
handle SIGSEGV nostop noprint pass
handle SIGUSR2 nostop noprint pass
set $hil_trace = 0

break roctxRangePushA
commands
  silent
  printf "HIL_REGION %s\n", $rdi
  set $hil_trace = 1
  continue
end

break roctxRangePop
commands
  silent
  set $hil_trace = 0
  continue
end

break hipMemcpyWithStream if $hil_trace
commands
  silent
  printf "HIL_API hipMemcpyWithStream bytes=%lu kind=%u stream=%p\n", $rdx, $ecx, $r8
  info symbol $pc
  continue
end

break hipMemcpyAsync if $hil_trace
commands
  silent
  printf "HIL_API hipMemcpyAsync bytes=%lu kind=%u stream=%p\n", $rdx, $ecx, $r8
  info symbol $pc
  continue
end

break hipGraphLaunch if $hil_trace
commands
  silent
  printf "HIL_API hipGraphLaunch stream=%p\n", $rsi
  info symbol $pc
  continue
end

break hipStreamSynchronize if $hil_trace
commands
  silent
  printf "HIL_API hipStreamSynchronize stream=%p\n", $rdi
  info symbol $pc
  continue
end

run
