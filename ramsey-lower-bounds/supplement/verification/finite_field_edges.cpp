// Write upper-triangle edge digits for the finite-field graphs in the paper.
// Vertices are in increasing order and each row is followed by the next row.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

namespace {
bool write_six_blocks(const char* rule) {
    // Each of the 21 unordered layer pairs (including diagonals) contributes
    // four entries, for zero difference and the three nonzero cubic cosets.
    if (strlen(rule) != 84) return false;
    int pos = 0;
    for (int a = 0; a < 6; ++a) {
        for (int b = a; b < 6; ++b) {
            for (int c = 0; c < 4; ++c, ++pos) {
                if (a == b && c == 0) {
                    if (rule[pos] != '-') return false;
                } else if (rule[pos] != '0' && rule[pos] != '1') {
                    return false;
                }
            }
        }
    }
    constexpr int q = 67;
    int classes[q]{};
    int v = 1;
    for (int power = 0; power < q - 1; ++power) {
        if (classes[v] != 0) return false;
        classes[v] = 1 + power % 3;
        v = 2 * v % q;
    }
    if (v != 1) return false;
    for (int i = 0; i < 6*q; ++i) {
        for (int j = i+1; j < 6*q; ++j) {
            const int d = (i%q - j%q + q) % q;
            const int a = i/q, b = j/q;
            const int pair = a*(13-a)/2 + (b-a);
            if (putchar(rule[4*pair + classes[d]]) == EOF) return false;
        }
    }
    return true;
}

bool write_paley(int q, bool nonsquares) {
    constexpr int max_q = 4093;
    if (q < 5 || q > max_q || q % 4 != 1) return false;
    for (int d = 2; d*d <= q; ++d) if (q%d == 0) return false;
    unsigned char square[max_q+1]{};
    for (int v = 1; v < q; ++v) square[(v*v)%q] = 1;
    for (int i = 0; i < q; ++i) {
        for (int j = i+1; j < q; ++j) {
            const bool edge = (square[j-i] != 0) != nonsquares;
            if (putchar(edge ? '1' : '0') == EOF) return false;
        }
    }
    return true;
}
}

int main(int argc, char** argv) {
    bool ok = false;
    if (argc == 3 && strcmp(argv[1], "six") == 0) {
        ok = write_six_blocks(argv[2]);
    } else if (argc == 3 && (strcmp(argv[1], "square") == 0 ||
                              strcmp(argv[1], "nonsquare") == 0)) {
        char* end = nullptr;
        const long q = strtol(argv[2], &end, 10);
        if (end != argv[2] && *end == '\0' && q >= 5 && q <= 4093)
            ok = write_paley(static_cast<int>(q), strcmp(argv[1], "nonsquare") == 0);
    } else {
        fputs("Usage: finite_field_edges six MASK | square PRIME | nonsquare PRIME\n", stderr);
        return 2;
    }
    return ok && fflush(stdout) == 0 ? 0 : 1;
}
