call bodies%enter_device
call bodies%segments_visible(a, b, on_gpu, device=.true.)                ! the same, on the device
call bodies%exit_device
