// Count projection multiplicities for true, merged Collatz endpoints.
// The order key rotates the low h bits to the front before sorting.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using Word = std::uint64_t;
using Wide = unsigned __int128;

struct Counter {
    int m, k, h;
    Word q, d, inv;
    std::vector<int> need;
    std::vector<Word> three, keys;

    Counter(int m, int k, int h)
        : m(m), k(k), h(h), q(Word(1) << m), d(1), inv(1), need(m + 1), three(m + 1, 1) {
        for (int i = 1; i <= m; ++i) {
            three[i] = 3 * three[i - 1];
            need[i] = need[i - 1] + (three[need[i - 1]] < (Word(1) << i));
        }
        d = three[k];
        // Multiplication by the odd d is invertible mod 2^m.
        for (int i = 1; i < m; ++i)
            if ((d * inv >> i) & 1)
                inv += Word(1) << i;
        if ((d * inv) % q != 1)
            throw std::logic_error("Inverse");
        std::vector<Word> counts(m + 1);
        counts[0] = 1;
        for (int i = 1; i <= m; ++i)
            for (int w = i; w >= 0; --w)
                counts[w] = (w >= need[i]) ? (counts[w] + counts[w - 1]) : 0;
        if (counts[k] > 300000000)
            throw std::invalid_argument("Too many words to sort");
        keys.reserve(counts[k]);
    }

    void walk(int i, int w, Wide c) {
        if (w < need[i] || w + m - i < k)
            return;
        if (i == m) {
            Word a = (-Word(c) * inv) & (q - 1);
            Wide num = Wide(d) * a + c;
            if (num % q != 0 || num >= 2 * Wide(d) * q)
                throw std::logic_error("Endpoint");
            Word x = Word(num >> m) & (q - 1);
            keys.push_back(((x << (m - h)) & (q - 1)) | (x >> h));
            return;
        }
        walk(i + 1, w, c);
        if (w < k)
            walk(i + 1, w + 1, c + (Wide(three[k - w - 1]) << i));
    }

    // A second pass obtains the same endpoints from the shortcut recurrence.
    // Adding the next input bit adds 3^w to the current state, toggling parity.
    // Compare before sorting so this checks every individual word.
    void replay(int i, int w, Word t, std::size_t &index) const {
        if (three[w] < (Word(1) << i) || k - w > m - i)
            return;
        if (i == m) {
            Word x = t % q;
            if (index >= keys.size() ||
                keys[index++] != (x % (Word(1) << h)) * (q >> h) + (x >> h))
                throw std::logic_error("Recurrence disagrees with endpoint formula");
            return;
        }
        Word other = t + three[w];
        replay(i + 1, w, ((t & 1) ? other : t) / 2, index);
        if (w < k)
            replay(i + 1, w + 1, (3 * ((t & 1) ? t : other) + 1) / 2, index);
    }

    void report() {
        std::sort(keys.begin(), keys.end());
        std::map<Word, Word> hist;
        Word total = 0;
        for (std::size_t i = 0; i < keys.size();) {
            Word label = keys[i] >> (m - h), count = 0;
            do {
                ++count;
                Word x = keys[i];
                do
                    ++i;
                while (i < keys.size() && keys[i] == x);
            } while (i < keys.size() && (keys[i] >> (m - h)) == label);
            total += count;
            ++hist[count];
        }
        for (auto [size, freq] : hist)
            std::cout << m << "," << k << "," << h << "," << keys.size() << "," << total
                      << "," << size << "," << freq << "\n";
    }
};

int main(int argc, char **argv) {
    if (argc != 4)
        throw std::invalid_argument("Use m k h");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]), h = std::stoi(argv[3]);
    if (m < 1 || m > 38 || k < 1 || k > m || h < 0 || h > m)
        throw std::invalid_argument("Parameter range");
    Counter count(m, k, h);
    count.walk(0, 0, 0);
    std::size_t index = 0;
    count.replay(0, 0, 0, index);
    if (index != count.keys.size())
        throw std::logic_error("Endpoint count");
    count.report();
}
