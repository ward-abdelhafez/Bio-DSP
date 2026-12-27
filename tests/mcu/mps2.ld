/* QEMU mps2-an386 / mps2-an500: 4 MB code at 0, 4 MB RAM at 0x20000000.
 * QEMU loads .data straight into RAM, so startup.c does not copy it. */
ENTRY(Reset_Handler)
MEMORY {
  FLASH (rx)  : ORIGIN = 0x00000000, LENGTH = 4M
  RAM   (rwx) : ORIGIN = 0x20000000, LENGTH = 4M
}
SECTIONS {
  .text : {
    KEEP(*(.vectors))
    *(.text* .rodata* .gnu.linkonce.t* .gnu.linkonce.r*)
    . = ALIGN(4);
    KEEP(*(.eh_frame*))
  } > FLASH
  .ARM.extab : { *(.ARM.extab*) } > FLASH
  .ARM.exidx : { __exidx_start = .; *(.ARM.exidx*) __exidx_end = .; } > FLASH
  .init_array : {
    __preinit_array_start = .; KEEP(*(.preinit_array*)) __preinit_array_end = .;
    __init_array_start = .; KEEP(*(SORT(.init_array.*))) KEEP(*(.init_array)) __init_array_end = .;
    __fini_array_start = .; KEEP(*(SORT(.fini_array.*))) KEEP(*(.fini_array)) __fini_array_end = .;
  } > FLASH
  .data : { *(.data*) . = ALIGN(8); } > RAM
  .bss (NOLOAD) : {
    __bss_start__ = .; *(.bss* COMMON) . = ALIGN(8); __bss_end__ = .;
  } > RAM
  end = .;
  __stack_top__ = ORIGIN(RAM) + LENGTH(RAM);
}
