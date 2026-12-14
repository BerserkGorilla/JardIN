# Builds the JardIN solver library used by main.py (ctypes).
#   make            (MSYS2 / Linux / macOS)
#   mingw32-make    (Windows without MSYS2 make)
# The library is a shared object, not a program: there is no main().

# gcc unless another compiler is given (make CC=clang); make's built-in
# default "cc" does not exist everywhere
ifeq ($(origin CC),default)
    CC = gcc
endif
CFLAGS ?= -std=c99 -O2 -Wall -Wextra
SOURCES = direct_methods.c symmetry_recovery.c atom_assignment.c \
          structure_building.c educational.c intrinsic_phasing.c \
          charge_flipping.c fft.c \
          parallel.c refinement.c parameters.c chemistry_check.c
HEADERS = jardin.h

ifeq ($(OS),Windows_NT)
    LIBRARY = backends/direct_methods.dll
    LIBFLAGS = -shared -static-libgcc
else
    LIBRARY = backends/libdirect_methods.so
    LIBFLAGS = -shared -fPIC -pthread
endif
# Windows uses Win32 threads (parallel.c): no extra library to link or ship

all: $(LIBRARY)

$(LIBRARY): $(SOURCES) $(HEADERS) | backends
	$(CC) $(CFLAGS) $(LIBFLAGS) $(SOURCES) -o $@ -lm

backends:
	mkdir backends

# the desktop program (jardin_gui.py) as dist/JardIN/ - needs pyinstaller
exe: $(LIBRARY)
	python build_exe.py

.PHONY: all exe
