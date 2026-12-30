CC        := cc
CFLAGS    := -std=c11 -O2 -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow -Iinclude
ASANFLAGS := -std=c11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
             -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow -Iinclude
LDFLAGS   := -lm

CORE_SRCS := src/notomo_calib.c src/notomo_synth.c src/notomo_bistatic.c src/notomo_json.c
CORE_OBJS := $(patsubst src/%.c,build/%.o,$(CORE_SRCS))

.PHONY: all p10 nm test asan check clean

all: build/notomo_verify build/contract_test

build:
	mkdir -p build

build/%.o: src/%.c include/notomo.h | build
	$(CC) $(CFLAGS) -c $< -o $@

build/notomo_verify: $(CORE_SRCS) tools/notomo_verify.c include/notomo.h | build
	$(CC) $(CFLAGS) $(CORE_SRCS) tools/notomo_verify.c -o $@ $(LDFLAGS)

build/contract_test: $(CORE_SRCS) tests/contract_test.c include/notomo.h | build
	$(CC) $(CFLAGS) $(CORE_SRCS) tests/contract_test.c -o $@ $(LDFLAGS)

p10:
	python3 tools/p10_check.py

nm: $(CORE_OBJS)
	@out=$$(nm $(CORE_OBJS) | awk '$$2 ~ /^[DdBb]$$/ {print}'); \
	count=$$(printf "%s" "$$out" | awk 'NF {c++} END {print c+0}'); \
	echo "STATIC_DATA_BSS_COUNT $$count"; \
	if [ "$$count" -ne 0 ]; then printf "%s\n" "$$out"; exit 1; fi

test: all
	./build/contract_test
	python3 tests/independent_tomo_ref.py

asan: | build
	$(CC) $(ASANFLAGS) $(CORE_SRCS) tests/contract_test.c -o build/contract_test_asan $(LDFLAGS)
	$(CC) $(ASANFLAGS) $(CORE_SRCS) tools/notomo_verify.c -o build/notomo_verify_asan $(LDFLAGS)
	./build/contract_test_asan

check: p10 nm test asan

clean:
	rm -rf build

.PHONY: tx_test
tx_test:
	$(CC) -std=c11 -O1 -g -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow -fsanitize=address,undefined -Iinclude src/softsim_gate.c src/notomo_ta_anchor.c tests/test_tx_variant.c -lm -o /tmp/NoTomo_tx_test
	/tmp/NoTomo_tx_test
	rm -f /tmp/NoTomo_tx_test
