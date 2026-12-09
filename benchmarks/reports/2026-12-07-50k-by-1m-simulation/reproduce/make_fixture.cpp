#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static uint64_t next_word(uint64_t &state) {
    uint64_t value = (state += 0x9e3779b97f4a7c15ULL);
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

int main(int argc, char **argv) {
    if (argc != 5) return 1;
    const std::string prefix = argv[1];
    const int n = std::stoi(argv[2]);
    const int p = std::stoi(argv[3]);
    uint64_t state = std::stoull(argv[4]);
    if (n <= 0 || p <= 0 || n % 4 != 0) return 1;

    std::ofstream calls(prefix + ".jgb2", std::ios::binary);
    std::ofstream means(prefix + ".mean.f32", std::ios::binary);
    std::ofstream norms(prefix + ".xpRinvx.f32", std::ios::binary);
    std::ofstream frequencies(prefix + ".afreq.f32", std::ios::binary);
    std::ofstream markers(prefix + ".markerid.txt");
    std::ofstream individuals(prefix + ".obsid.txt");
    std::ofstream selected(prefix + ".selected.i32", std::ios::binary);
    const int stride = n / 4;
    std::vector<char> packed(stride);
    if (!calls || !means || !norms || !frequencies || !markers || !individuals || !selected) return 1;

    for (int i = 1; i <= n; ++i) individuals << "id" << i << '\n';
    constexpr uint64_t low_bits = 0x5555555555555555ULL;
    double sum2pq = 0.0;
    for (int32_t j = 1; j <= p; ++j) {
        int dosage_sum = 0, squared_sum = 0;
        for (int position = 0; position < stride; position += 8) {
            uint64_t draws = next_word(state);
            if (j % 3 != 0) draws &= next_word(state);
            if (j % 3 == 1) draws &= next_word(state);
            uint64_t ones = (draws ^ (draws >> 1)) & low_bits;
            uint64_t twos = (draws & (draws >> 1)) & low_bits;
            const int bytes = std::min(8, stride - position);
            if (bytes < 8) {
                const uint64_t mask = (1ULL << (8 * bytes)) - 1;
                ones &= mask;
                twos &= mask;
            }
            const uint64_t word = ones | (twos << 1);
            std::memcpy(packed.data() + position, &word, bytes);
            const int n_ones = __builtin_popcountll(ones);
            const int n_twos = __builtin_popcountll(twos);
            dosage_sum += n_ones + 2 * n_twos;
            squared_sum += n_ones + 4 * n_twos;
        }

        const float mean = float(dosage_sum) / n;
        const float xp = float(squared_sum - double(dosage_sum) * dosage_sum / n);
        const float frequency = mean / 2;
        sum2pq += 2 * double(frequency) * (1 - double(frequency));

        calls.write(packed.data(), packed.size());
        means.write(reinterpret_cast<const char *>(&mean), sizeof(mean));
        norms.write(reinterpret_cast<const char *>(&xp), sizeof(xp));
        frequencies.write(reinterpret_cast<const char *>(&frequency), sizeof(frequency));
        selected.write(reinterpret_cast<const char *>(&j), sizeof(j));
        markers << "snp" << j << '\n';
        if (j % 250000 == 0) std::cout << "Packed " << j << " SNPs" << std::endl;
    }

    calls.close();
    means.close();
    norms.close();
    frequencies.close();
    selected.close();
    markers.close();
    individuals.close();
    if (!calls || !means || !norms || !frequencies || !markers || !individuals || !selected) return 1;

    std::ofstream metadata(prefix + ".meta");
    metadata << std::setprecision(17) << "version\t1\n"
        << "data_path\t" << prefix << ".jgb2\n"
        << "obs_path\t" << prefix << ".obsid.txt\n"
        << "marker_path\t" << prefix << ".markerid.txt\n"
        << "selected_path\t" << prefix << ".selected.i32\n"
        << "mean_path\t" << prefix << ".mean.f32\n"
        << "xp_path\t" << prefix << ".xpRinvx.f32\n"
        << "afreq_path\t" << prefix << ".afreq.f32\n"
        << "nObs\t" << n << '\n'
        << "nMarkers\t" << p << '\n'
        << "nMarkersAll\t" << p << '\n'
        << "stride_bytes\t" << stride << '\n'
        << "centered\t1\n"
        << "sum2pq\t" << sum2pq << '\n';
    metadata.close();
    return metadata ? 0 : 1;
}
