/* Minimal bare-metal startup for QEMU's ARM MPS2 boards. Output and exit go
 * through semihosting (newlib rdimon). Test support only, not part of the library. */
#include <stdint.h>
#include <stdlib.h>

extern uint32_t __bss_start__[], __bss_end__[], __stack_top__[];
extern void __libc_init_array(void);
extern void initialise_monitor_handles(void);
extern int main(void);

void* __dso_handle = 0;
void _init(void) {}
void _fini(void) {}

void Reset_Handler(void);

static void Fault_Handler(void) {
  /* SYS_EXIT_EXTENDED with a non-zero code, so that a crash fails the run. */
  uint32_t args[2] = {0x20026u, 99u};
  register uint32_t r0 __asm__("r0") = 0x20u;
  register uint32_t* r1 __asm__("r1") = args;
  __asm__ volatile("bkpt 0xAB" : : "r"(r0), "r"(r1) : "memory");
  for (;;) {
  }
}

__attribute__((section(".vectors"), used)) static const uintptr_t vectors[16] = {
    (uintptr_t)__stack_top__,  (uintptr_t)Reset_Handler,  (uintptr_t)Fault_Handler,
    (uintptr_t)Fault_Handler,  (uintptr_t)Fault_Handler,  (uintptr_t)Fault_Handler,
    (uintptr_t)Fault_Handler,
};

void Reset_Handler(void) {
#if defined(__ARM_FP)
  *(volatile uint32_t*)0xE000ED88u |= 0xFu << 20; /* CPACR: enable the FPU */
  __asm__ volatile("dsb\n isb");
#endif
  for (uint32_t* p = __bss_start__; p < __bss_end__; ++p) {
    *p = 0;
  }
  initialise_monitor_handles();
  __libc_init_array();
  exit(main());
}
