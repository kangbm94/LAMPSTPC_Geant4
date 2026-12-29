# Use the same CMake configuration from the project root and build directory.
BUILD_DIR ?= build

.PHONY: all LAMPSMC clean visclean
all: LAMPSMC

LAMPSMC: $(BUILD_DIR)/CMakeCache.txt
	+cmake --build "$(BUILD_DIR)" --target LAMPSMC

$(BUILD_DIR)/CMakeCache.txt:
	cmake -S . -B "$(BUILD_DIR)"

clean:
	cmake --build "$(BUILD_DIR)" --target clean

visclean:
	rm -f g4*.prim g4*.eps g4*.wrl .DAWN_*
