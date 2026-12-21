#include <iostream>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <gmp.h>
#include <omp.h>

using namespace std;

bool check_agrawal_r5_cpp(const mpz_t n) {
    if (mpz_fdiv_ui(n, 5) == 0) return false;

    mpz_t n2;
    mpz_init(n2);
    mpz_mul(n2, n, n);
    unsigned long mod5 = mpz_fdiv_ui(n2, 5);
    mpz_clear(n2);
    if (mod5 == 1) return false;

    mpz_t r0, r1, r2, r3, r4, b0, b1, b2, b3, b4, t0, t1, t2, t3, t4, tmp1, n_minus_1;
    mpz_inits(r0, r1, r2, r3, r4, b0, b1, b2, b3, b4, t0, t1, t2, t3, t4, tmp1, n_minus_1, NULL);
    mpz_sub_ui(n_minus_1, n, 1);

    mpz_set_ui(r0, 1); mpz_set_ui(r1, 0); mpz_set_ui(r2, 0); mpz_set_ui(r3, 0); mpz_set_ui(r4, 0);
    mpz_set(b0, n_minus_1); mpz_set_ui(b1, 1); mpz_set_ui(b2, 0); mpz_set_ui(b3, 0); mpz_set_ui(b4, 0);

    size_t bits = mpz_sizeinbase(n, 2);
    for (size_t bit = 0; bit < bits; ++bit) {
        if (mpz_tstbit(n, bit)) {
            mpz_mul(t0, r0, b0); mpz_addmul(t0, r1, b4); mpz_addmul(t0, r2, b3); mpz_addmul(t0, r3, b2); mpz_addmul(t0, r4, b1);
            mpz_mul(t1, r0, b1); mpz_addmul(t1, r1, b0); mpz_addmul(t1, r2, b4); mpz_addmul(t1, r3, b3); mpz_addmul(t1, r4, b2);
            mpz_mul(t2, r0, b2); mpz_addmul(t2, r1, b1); mpz_addmul(t2, r2, b0); mpz_addmul(t2, r3, b4); mpz_addmul(t2, r4, b3);
            mpz_mul(t3, r0, b3); mpz_addmul(t3, r1, b2); mpz_addmul(t3, r2, b1); mpz_addmul(t3, r3, b0); mpz_addmul(t3, r4, b4);
            mpz_mul(t4, r0, b4); mpz_addmul(t4, r1, b3); mpz_addmul(t4, r2, b2); mpz_addmul(t4, r3, b1); mpz_addmul(t4, r4, b0);
            mpz_mod(r0, t0, n); mpz_mod(r1, t1, n); mpz_mod(r2, t2, n); mpz_mod(r3, t3, n); mpz_mod(r4, t4, n);
        }
        if (bit + 1 < bits) {
            mpz_mul(tmp1, b1, b4); mpz_addmul(tmp1, b2, b3); mpz_mul_ui(t0, tmp1, 2); mpz_addmul(t0, b0, b0);
            mpz_mul(tmp1, b0, b1); mpz_addmul(tmp1, b2, b4); mpz_mul_ui(t1, tmp1, 2); mpz_addmul(t1, b3, b3);
            mpz_mul(tmp1, b0, b2); mpz_addmul(tmp1, b3, b4); mpz_mul_ui(t2, tmp1, 2); mpz_addmul(t2, b1, b1);
            mpz_mul(tmp1, b0, b3); mpz_addmul(tmp1, b1, b2); mpz_mul_ui(t3, tmp1, 2); mpz_addmul(t3, b4, b4);
            mpz_mul(tmp1, b0, b4); mpz_addmul(tmp1, b1, b3); mpz_mul_ui(t4, tmp1, 2); mpz_addmul(t4, b2, b2);
            mpz_mod(b0, t0, n); mpz_mod(b1, t1, n); mpz_mod(b2, t2, n); mpz_mod(b3, t3, n); mpz_mod(b4, t4, n);
        }
    }

    unsigned long target_idx = mpz_fdiv_ui(n, 5);
    bool match = true;
    vector<mpz_t*> coeffs = {&r0, &r1, &r2, &r3, &r4};
    for (unsigned long i = 0; i < 5; ++i) {
        if (i == 0 && mpz_cmp(*coeffs.at(i), n_minus_1) != 0) match = false;
        else if (i == target_idx && mpz_cmp_ui(*coeffs.at(i), 1) != 0) match = false;
        else if (i != 0 && i != target_idx && mpz_cmp_ui(*coeffs.at(i), 0) != 0) match = false;
    }

    mpz_clears(r0, r1, r2, r3, r4, b0, b1, b2, b3, b4, t0, t1, t2, t3, t4, tmp1, n_minus_1, NULL);
    return match;
}

unsigned long long mod_inverse(unsigned long long a, unsigned long long m) {
    long long m0 = m, t, q, x0 = 0, x1 = 1;
    if (m == 1) return 0;
    while (a > 1) {
        q = a / m; t = m; m = a % m; a = t; t = x0; x0 = x1 - q * x0; x1 = t;
    }
    return (x1 < 0) ? x1 + m0 : x1;
}

unsigned long long gcd_ull(unsigned long long a, unsigned long long b) {
    while (b) { a %= b; swap(a, b); }
    return a;
}

int main(int argc, char* argv[]) {
    const int TOPLAM_HEDEF = (argc > 1) ? atoi(*(argv + 1)) : 1000;
    // L = 2^5 * 3 * 7 * 11 * 13 * 17 * 19 = 16,336,320 (23-65 basamak icin ideal)
    const unsigned long long L = 16336320ULL;
    vector<unsigned long long> primes;
    mpz_t p_mpz; mpz_init(p_mpz);

    for (unsigned long long d = 1; d * d <= L; ++d) {
        if (L % d == 0) {
            vector<unsigned long long> divs = {d};
            if (d * d != L) divs.push_back(L / d);
            for (unsigned long long div_val : divs) {
                unsigned long long p = div_val + 1;
                if (p > 19 && L % p != 0) {
                    mpz_set_ui(p_mpz, p);
                    if (mpz_probab_prime_p(p_mpz, 25) > 0) primes.push_back(p);
                }
            }
        }
    }
    mpz_clear(p_mpz);

    unordered_map<unsigned long long, vector<pair<unsigned long long, unsigned long long>>> pair_map;
    for (size_t i = 0; i < primes.size(); ++i)
        for (size_t j = i + 1; j < primes.size(); ++j)
            pair_map[(primes.at(i) * primes.at(j)) % L].push_back({primes.at(i), primes.at(j)});

    cout << "10^23 - 10^65 Araligi Carmichael Motoru Hazir! Hedef: " << TOPLAM_HEDEF << " adet sayi.\n\n" << flush;

    int toplam_test = 0, karsit_sayisi = 0;
    unordered_set<string> gecmis;
    mpz_t global_alt, global_ust;
    mpz_inits(global_alt, global_ust, NULL);
    mpz_ui_pow_ui(global_alt, 10, 23);
    mpz_ui_pow_ui(global_ust, 10, 65);

    auto t0 = chrono::high_resolution_clock::now();

    #pragma omp parallel
    {
        mt19937_64 rng(random_device{}() + omp_get_thread_num());
        uniform_int_distribution<int> basamak_dist(24, 65);
        vector<unsigned long long> local_primes = primes;
        mpz_t n_cek, n_kismi, n_tam, tmp, cek_alt, cek_ust;
        mpz_inits(n_cek, n_kismi, n_tam, tmp, cek_alt, cek_ust, NULL);

        while (true) {
            int current_count;
            #pragma omp atomic read
            current_count = toplam_test;
            if (current_count >= TOPLAM_HEDEF) break;

            // Her denemede 24 ile 65 basamak arasinda rastgele bir hedef uzunluk sec
            int hedef_basamak = basamak_dist(rng);
            int cek_hedef = max(8, hedef_basamak - 15);
            mpz_ui_pow_ui(cek_alt, 10, cek_hedef - 2);
            mpz_ui_pow_ui(cek_ust, 10, cek_hedef + 2);

            shuffle(local_primes.begin(), local_primes.end(), rng);
            mpz_set_ui(n_cek, 1);
            unordered_set<unsigned long long> used;

            for (size_t i = 0; i < local_primes.size(); ++i) {
                mpz_mul_ui(tmp, n_cek, local_primes.at(i));
                if (mpz_cmp(tmp, cek_ust) < 0) { mpz_set(n_cek, tmp); used.insert(local_primes.at(i)); }
                if (mpz_cmp(n_cek, cek_alt) >= 0) break;
            }
            if (mpz_cmp(n_cek, cek_alt) < 0) continue;

            for (unsigned long long p_ek : primes) {
                #pragma omp atomic read
                current_count = toplam_test;
                if (current_count >= TOPLAM_HEDEF) break;
                if (used.count(p_ek)) continue;

                mpz_mul_ui(n_kismi, n_cek, p_ek);
                unsigned long long mevcut_mod = mpz_fdiv_ui(n_kismi, L);
                if (gcd_ull(mevcut_mod, L) != 1) continue;
                unsigned long long gereken_mod = mod_inverse(mevcut_mod, L);

                auto it = pair_map.find(gereken_mod);
                if (it != pair_map.end()) {
                    for (auto& pr : it->second) {
                        #pragma omp atomic read
                        current_count = toplam_test;
                        if (current_count >= TOPLAM_HEDEF) break;
                        if (used.count(pr.first) || used.count(pr.second) || pr.first == p_ek || pr.second == p_ek) continue;

                        mpz_mul_ui(n_tam, n_kismi, pr.first);
                        mpz_mul_ui(n_tam, n_tam, pr.second);

                        if (mpz_cmp(n_tam, global_alt) >= 0 && mpz_cmp(n_tam, global_ust) < 0 && mpz_fdiv_ui(n_tam, L) == 1) {
                            char* str_n = mpz_get_str(NULL, 10, n_tam);
                            string s_n(str_n);
                            free(str_n);

                            bool is_new = false;
                            #pragma omp critical
                            {
                                if (toplam_test < TOPLAM_HEDEF && !gecmis.count(s_n)) {
                                    gecmis.insert(s_n); toplam_test++; current_count = toplam_test; is_new = true;
                                }
                            }

                            if (is_new) {
                                bool karsit = check_agrawal_r5_cpp(n_tam);
                                double elapsed = chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
                                #pragma omp critical
                                {
                                    if (karsit) {
                                        karsit_sayisi++;
                                        cout << "[" << current_count << "/" << TOPLAM_HEDEF << "] (" << s_n.length() << " basamak, " << elapsed << " sn) -> n = " << s_n << " | r = 5 -> !!! KARSIT ORNEK BULUNDU !!!\n" << flush;
                                    } else {
                                        cout << "[" << current_count << "/" << TOPLAM_HEDEF << "] (" << s_n.length() << " basamak, " << elapsed << " sn) -> n = " << s_n << " | r = 5 -> Sagladi\n" << flush;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        mpz_clears(n_cek, n_kismi, n_tam, tmp, cek_alt, cek_ust, NULL);
    }

    double total_sec = chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
    cout << "\nTAMAMLANDI! " << toplam_test << " adet Carmichael sayisi (10^23 - 10^65) " << total_sec << " saniyede test edildi.\n";
    cout << "Bulunan karsit ornek sayisi: " << karsit_sayisi << "\n";
    mpz_clears(global_alt, global_ust, NULL);
    return 0;
}
