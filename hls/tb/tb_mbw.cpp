// ============================================================================
// tb_mbw.cpp -- C test bench of the HLS kernel against a golden vector set
//
//   tb <vectors dir> <set name> <window 0..3> <log2k>
//
// Reads <set>_in.txt (gap first re im) and <set>_out.txt (bin psd clock), feeds the
// samples to mbw_top() chunk by chunk and compares every PSD word and its bin.
// ============================================================================
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "mbw_hls.h"

int main(int argc, char** argv) {
    if (argc < 5) {
        std::printf("usage: tb <vectors dir> <set> <window> <log2k>\n");
        return 2;
    }
    const std::string dir = argv[1], name = argv[2];
    const int window = std::atoi(argv[3]), log2k = std::atoi(argv[4]);

    std::vector<long long> re, im;
    std::vector<int> first;
    {
        FILE* f = std::fopen((dir + "/" + name + "_in.txt").c_str(), "r");
        if (!f) { std::printf("FAIL: cannot open %s_in.txt\n", name.c_str()); return 1; }
        long long g, fi, a, b;
        while (std::fscanf(f, "%lld %lld %lld %lld", &g, &fi, &a, &b) == 4) {
            first.push_back((int)fi); re.push_back(a); im.push_back(b);
        }
        std::fclose(f);
    }
    std::vector<long long> ebin, eval;
    {
        FILE* f = std::fopen((dir + "/" + name + "_out.txt").c_str(), "r");
        if (!f) { std::printf("FAIL: cannot open %s_out.txt\n", name.c_str()); return 1; }
        long long b, v, c;
        while (std::fscanf(f, "%lld %lld %lld", &b, &v, &c) == 3) { ebin.push_back(b); eval.push_back(v); }
        std::fclose(f);
    }
    if (re.size() % 64) { std::printf("FAIL: %zu samples are not whole chunks\n", re.size()); return 1; }

    mbw_reset();
    hls::stream<mbw_in> sin("in");
    hls::stream<mbw_out> sout("out");
    size_t nout = 0, nerr = 0, nlast = 0;
    for (size_t c = 0; c < re.size() / 64; ++c) {
        for (int i = 0; i < 64; ++i) {
            mbw_in s;
            s.re = (long long)re[64 * c + i];
            s.im = (long long)im[64 * c + i];
            s.first = first[64 * c + i] != 0;
            sin.write(s);
        }
        mbw_top(sin, sout, window, log2k);
        while (!sout.empty()) {
            const mbw_out o = sout.read();
            const long long v = (long long)o.psd, b = (long long)o.bin;
            if (nout >= eval.size()) { ++nerr; ++nout; continue; }
            if (v != eval[nout] || b != ebin[nout]) {
                if (++nerr < 10)
                    std::printf("MISMATCH word %zu: bin %lld psd %lld, expected bin %lld psd %lld\n", nout, b, v,
                                ebin[nout], eval[nout]);
            }
            if (o.last != (ebin[nout] == 127)) ++nlast;
            ++nout;
        }
    }
    if (nerr == 0 && nlast == 0 && nout == eval.size()) {
        std::printf("PASS %s: %zu samples, %zu PSD words bit-exact\n", name.c_str(), re.size(), nout);
        return 0;
    }
    std::printf("FAIL %s: %zu value errors, %zu last-flag errors, %zu/%zu words\n", name.c_str(), nerr, nlast, nout,
                eval.size());
    return 1;
}
