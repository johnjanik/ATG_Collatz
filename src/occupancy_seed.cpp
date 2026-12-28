// A direct valuation-resolved seed for the eighteenth correlation moment.
// Input is the 2^17 upward grid of density weights, indexed by parity count.
#include "ntt.hpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using ntt::Word;
using Small = ntt::Plan<2013265921, 31>;
using U = std::uint64_t;
using Wide = __uint128_t;
constexpr U S = U(1) << 17;
constexpr U unit = U(1) << 40;

template<class Plan> std::vector<Word> autocorrelation(std::vector<Word> a) {
    Plan::transform(a, false);
    // Frequencies are emitted in bit-reversed order. Negation reverses
    // the indices on each dyadic interval [b,2b) and fixes zero.
    a[0] = U(a[0])*a[0] % Plan::modulus;
    for (size_t b=1; b<a.size(); b*=2)
        for (size_t i=b; i<=3*b-1-i; ++i) {
            size_t j = 3*b-1-i;
            a[i] = a[j] = U(a[i])*a[j] % Plan::modulus;
        }
    Plan::transform(a, true);
    return a;
}

Wide power18(U x, bool upper) {
    if (x>4*unit) throw std::overflow_error("Density");
    Wide result = unit;
    // At the penultimate step result <= 2^40 * 4^17.
    for (int j=0; j<18; ++j)
        result = (result*x+(upper ? unit-1 : 0)) >> 40;
    return result;
}

std::string decimal(Wide x) {
    std::string s;
    do {
        s.push_back('0'+x%10);
        x /= 10;
    } while (x);
    return {s.rbegin(), s.rend()};
}
} // namespace

int main() {
    int r;
    if (!(std::cin>>r) || r<5 || r>26) return 1;
    Word n = 1u<<r;
    std::vector<Word> f(n), weights(r+1);
    for (Word &w: weights)
        if (!(std::cin>>w) || w>=Small::modulus) return 1;
    Wide norm = 0;
    for (Word i=0; i<n; ++i) {
        U x = i;
        int k = 0;
        for (int j=0; j<r; ++j) {
            k += x&1;
            x = (x&1) ? (3*x+1)/2 : x/2;
        }
        f[i] = weights[k];
        norm += U(f[i])*f[i];
    }
    constexpr U p = Small::modulus, q = ntt::Long::modulus;
    if (norm>=p*q) throw std::overflow_error("CRT");
    auto a = autocorrelation<Small>(f);
    auto b = autocorrelation<ntt::Long>(std::move(f));
    const U inv = ntt::Long::power(p,q-2);
    auto read = [&](Word j) {
        U x = a[j]+p*((U(b[j])+q-a[j])%q*inv%q);
        if (x>norm) throw std::overflow_error("Correlation");
        return x;
    };
    U den = 2*U(n)*S*S, err = U(n)*(2*S+1);
    auto round_up = [&](U v) { return U((Wide(v)*unit+den-1)/den); };
    std::cout<<"depth,valuation,numerator\n";
    for (int v=0; v<r; ++v) {
        std::vector<U> mean, contrast;
        for (Word i=(v==r-1 ? 0 : 1u<<v); i<n/2; i+=2u<<v) {
            U x = read(i), y = read(i+n/2);
            mean.push_back(round_up(x+y));
            contrast.push_back(round_up(std::max(x,y)-std::min(x,y)+err));
        }
        std::sort(mean.rbegin(),mean.rend());
        std::sort(contrast.rbegin(),contrast.rend());
        Wide value = 0;
        for (size_t j=0; j<mean.size(); ++j) {
            U x = mean[j], y = contrast[j];
            value += power18(x+y, true)+power18(std::max(x,y)-std::min(x,y),true)
                     -2*power18(x,false);
        }
        std::cout<<r<<','<<v<<','<<decimal(value)<<'\n';
    }
}
