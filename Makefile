# solidmesh build. GNU make and a C++17 compiler; nothing else.
#
#   make            build the library and the unit tests
#   make test       build everything and run the unit tests
#   make clean      remove build/
#
# The exact predicates need strict IEEE double arithmetic, so the build turns
# off floating-point contraction (no fused multiply-add) and must never be
# given -ffast-math.

CXX       ?= g++
BUILD     ?= build
OPT       ?= -O2
WARN      := -Wall -Wextra -Wpedantic
STRICT_FP := -ffp-contract=off -fno-fast-math
CPPFLAGS  += -Iinclude
CXXFLAGS  += -std=c++17 $(OPT) $(WARN) $(STRICT_FP)
DEPFLAGS   = -MMD -MP

LIB_SRC  := $(sort $(wildcard src/*.cpp))
TEST_SRC := $(sort $(wildcard tests/*.cpp))

LIB_OBJ  := $(LIB_SRC:%.cpp=$(BUILD)/%.o)
TEST_OBJ := $(TEST_SRC:%.cpp=$(BUILD)/%.o)

LIB      := $(BUILD)/libsolidmesh.a
TESTBIN  := $(BUILD)/run_tests

.PHONY: all test unit-test clean

all: $(LIB) $(TESTBIN)

$(LIB): $(LIB_OBJ)
	@mkdir -p $(dir $@)
	$(AR) rcs $@ $^

$(TESTBIN): $(TEST_OBJ) $(LIB)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $(TEST_OBJ) $(LIB)

$(BUILD)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

test: unit-test

unit-test: $(TESTBIN)
	$(TESTBIN)

clean:
	rm -rf $(BUILD)

-include $(LIB_OBJ:.o=.d) $(TEST_OBJ:.o=.d)
