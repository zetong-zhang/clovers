# CLOVERS Makefile
#
# Build:    make
#           make OPENMP=0            no OpenMP (no libgomp/libomp needed)
#           make NATIVE=1            native CPU build (AVX/FMA/AVX2 on x86; native ISA on AArch64)
#           make STATIC=1            static binary
#           make WEB=1               enable the web-service build features
# Install:  make install PREFIX=/usr
#
# Overridable: CXX CPPFLAGS CXXFLAGS LDFLAGS LDLIBS PREFIX DESTDIR INSTALL

SRC_DIR     := src
INC_DIR     := include
BUILD_DIR   := build
SCRIPTS_DIR := scripts

CXX      ?= c++
CPPFLAGS ?=
CXXFLAGS ?= -O3
LDFLAGS  ?=
LDLIBS   ?= -lz
INSTALL  ?= install
PREFIX   ?= /usr/local
DESTDIR  ?=

CXXFLAGS += -std=c++17
CPPFLAGS += -DZLIB

WEB    ?= 0
OPENMP ?= 1
NATIVE ?= 0
OPENMP_FLAGS ?= -fopenmp
OPENMP_LIBS  ?= -fopenmp

ifeq ($(OS),Windows_NT)
    # MinGW needs the C++/gomp runtimes bundled.
    STATIC ?= 1
else
    STATIC ?= 0
endif

ifeq ($(WEB),1)
    CPPFLAGS += -DWEB
endif

ifeq ($(OPENMP),1)
    CXXFLAGS += $(OPENMP_FLAGS)
    LDFLAGS  += $(OPENMP_LIBS)
endif

ifeq ($(NATIVE),1)
    TARGET_ARCH := $(shell $(CXX) -dumpmachine)
    ifeq ($(OS),Windows_NT)
        HOST_ARCH := $(PROCESSOR_ARCHITEW6432)
        ifeq ($(HOST_ARCH),)
            HOST_ARCH := $(PROCESSOR_ARCHITECTURE)
        endif
    else
        HOST_ARCH := $(shell uname -m 2>/dev/null)
    endif
    ifneq ($(filter aarch64% arm64% AARCH64% ARM64%,$(TARGET_ARCH)),)
        ifneq ($(filter aarch64 AARCH64 arm64 ARM64,$(HOST_ARCH)),)
            CXXFLAGS += -mcpu=native
        endif
    else
        CXXFLAGS += -mavx -mfma -mavx2
    endif
endif

ifeq ($(OS),Windows_NT)
    EXT       := .exe
    MKDIR_P   := mkdir
    CLEAN_CMD = powershell -NoProfile -NonInteractive -Command " \
        Remove-Item -Force -ErrorAction SilentlyContinue clovers.exe; \
        Remove-Item -Force -ErrorAction SilentlyContinue '$(SCRIPTS_DIR)/labeler.exe'; \
        Remove-Item -Recurse -Force -ErrorAction SilentlyContinue '$(BUILD_DIR)'; \
        if ((Test-Path -LiteralPath clovers.exe) -or \
            (Test-Path -LiteralPath '$(SCRIPTS_DIR)/labeler.exe') -or \
            (Test-Path -LiteralPath '$(BUILD_DIR)')) { exit 1 }; \
        exit 0"
else
    EXT       :=
    MKDIR_P   := mkdir -p
    CLEAN_CMD = rm -f clovers $(SCRIPTS_DIR)/labeler && rm -rf $(BUILD_DIR)
endif

ifeq ($(STATIC),1)
    LDFLAGS += -static
endif

ifeq ($(OS),Windows_NT)
    ifeq ($(STATIC),1)
        ifeq ($(OPENMP),1)
            WIN_TARGET := $(shell $(CXX) -dumpmachine)
            ifneq ($(filter aarch64-w64-windows-gnu aarch64-w64-mingw32%,$(WIN_TARGET)),)
                # llvm-mingw provides only the OpenMP import library on Windows.
                LDFLAGS += -fno-openmp -Wl,-Bdynamic -Wl,-lomp -Wl,-Bstatic
            endif
        endif
    endif
endif

SRC_FILES := $(wildcard $(SRC_DIR)/*.cpp)
OBJ_FILES := $(SRC_FILES:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)
HEADERS   := $(wildcard $(INC_DIR)/*.hpp)

CLOVERS := clovers$(EXT)
LABELER := $(SCRIPTS_DIR)/labeler$(EXT)
TARGETS := $(CLOVERS) $(LABELER)

.PHONY: all clean rebuild install native

all: $(TARGETS)

$(BUILD_DIR) $(SCRIPTS_DIR):
	$(MKDIR_P) $@

$(OBJ_FILES): $(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -I$(INC_DIR) -c $< -o $@

$(CLOVERS): $(BUILD_DIR)/svm.o $(BUILD_DIR)/Clovers.o
$(LABELER): $(BUILD_DIR)/svm.o $(BUILD_DIR)/Labeler.o

$(TARGETS): | $(SCRIPTS_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS) $(LDLIBS)

install: $(CLOVERS)
	$(INSTALL) -d $(DESTDIR)$(PREFIX)/bin
	$(INSTALL) -m 755 $(CLOVERS) $(DESTDIR)$(PREFIX)/bin/

native:
	$(MAKE) NATIVE=1 STATIC=1

clean:
	$(CLEAN_CMD)

rebuild: clean all
