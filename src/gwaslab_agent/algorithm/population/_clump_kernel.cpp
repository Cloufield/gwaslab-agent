#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace {
class Buffer {
 public:
    Py_buffer view{};
    ~Buffer() { if (view.obj) PyBuffer_Release(&view); }

    bool get(PyObject* object, int size, int dimensions, bool writable = false) {
        if (PyObject_GetBuffer(object, &view, PyBUF_C_CONTIGUOUS | (writable ? PyBUF_WRITABLE : 0)) < 0) {
            return false;
        }
        if (view.itemsize != size || view.ndim != dimensions) {
            PyErr_SetString(PyExc_ValueError, "Unexpected clumping buffer dimensions or item size");
            return false;
        }
        return true;
    }

    template <typename T> T* data() const { return static_cast<T*>(view.buf); }
    Py_ssize_t size(int axis) const { return view.shape[axis]; }
};

using Word = uint64_t;
constexpr int unphased_planes = 3;
constexpr int phased_planes = 5;

enum Plane { called, het, hom_alt, phased, first_alt };

int popcount(Word word) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(word);
#else
    word -= (word >> 1) & UINT64_C(0x5555555555555555);
    word = (word & UINT64_C(0x3333333333333333)) + ((word >> 2) & UINT64_C(0x3333333333333333));
    word = (word + (word >> 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
    return static_cast<int>((word * UINT64_C(0x0101010101010101)) >> 56);
#endif
}

void pack_rows(const int8_t* counts, const int8_t* phase, Word* output,
               Py_ssize_t rows, Py_ssize_t samples, int planes) {
    for (Py_ssize_t row = 0; row < rows; ++row) {
        const auto offset = row * samples;
        for (Py_ssize_t start = 0; start < samples; start += 64, output += planes) {
            const auto size = std::min<Py_ssize_t>(64, samples - start);
            Word valid = 0, heterozygotes = 0, homozygotes = 0;
            for (Py_ssize_t i = 0; i < size; ++i) {
                const int count = counts[offset + start + i];
                valid |= Word(count >= 0) << i;
                heterozygotes |= Word(count == 1) << i;
                homozygotes |= Word(count == 2) << i;
            }
            output[called] = valid;
            output[het] = heterozygotes;
            output[hom_alt] = homozygotes;
            if (planes == phased_planes) {
                Word known = 0, alt_first = 0;
                if (phase) {
                    for (Py_ssize_t i = 0; i < size; ++i) {
                        const int orientation = phase[offset + start + i];
                        known |= Word(orientation != 0) << i;
                        alt_first |= Word(orientation > 0) << i;
                    }
                }
                output[phased] = known & heterozygotes;
                output[first_alt] = alt_first & heterozygotes;
            }
        }
    }
}

struct PairStats {
    int64_t samples = 0;
    double first_sum = 0;
    double second_sum = 0;
    double known = 0;
    double ambiguous = 0;
};

PairStats hardcall_stats(const Word* first, const Word* second, Py_ssize_t stride, int planes, bool dosage_mode) {
    int64_t samples = 0, first_sum = 0, second_sum = 0, known = 0, ambiguous = 0, single_phase = 0;
    for (Py_ssize_t w = 0; w < stride; w += planes) {
        const Word* a = first + w;
        const Word* b = second + w;
        samples += popcount(a[called] & b[called]);
        first_sum += popcount(a[het] & b[called]) + 2 * popcount(a[hom_alt] & b[called]);
        second_sum += popcount(b[het] & a[called]) + 2 * popcount(b[hom_alt] & a[called]);
        known += popcount((a[het] & b[hom_alt]) | (b[het] & a[hom_alt])) + 2 * popcount(a[hom_alt] & b[hom_alt]);
        const Word double_het = a[het] & b[het];
        if (planes == phased_planes) {
            const Word both_phased = double_het & a[phased] & b[phased];
            known += popcount(both_phased & ~(a[first_alt] ^ b[first_alt]));
            ambiguous += popcount(double_het & ~both_phased);
            if (dosage_mode) single_phase += popcount(double_het & (a[phased] ^ b[phased]));
        } else {
            ambiguous += popcount(double_het);
        }
    }
    return {samples, double(first_sum), double(second_sum), known + 0.5 * single_phase,
            double(ambiguous - single_phase)};
}

void hardcall_haplotypes(const Word* packed, Py_ssize_t sample, float* haplotypes) {
    const Word* group = packed + (sample / 64) * phased_planes;
    const Word bit = Word{1} << (sample % 64);
    if (!(group[called] & bit)) {
        haplotypes[0] = haplotypes[1] = -9;
    } else if (group[het] & bit) {
        haplotypes[0] = group[phased] & bit ? float(bool(group[first_alt] & bit)) : 0.5F;
        haplotypes[1] = 1 - haplotypes[0];
    } else {
        haplotypes[0] = haplotypes[1] = float(bool(group[hom_alt] & bit));
    }
}

PairStats dosage_stats(const float* first, const float* second, const Word* packed_first,
                       const Word* packed_second, Py_ssize_t samples) {
    PairStats stats;
    for (Py_ssize_t s = 0; s < samples * 2; s += 2) {
        float scratch_first[2], scratch_second[2];
        if (!first) hardcall_haplotypes(packed_first, s / 2, scratch_first);
        if (!second) hardcall_haplotypes(packed_second, s / 2, scratch_second);
        const float* a = first ? first + s : scratch_first;
        const float* b = second ? second + s : scratch_second;
        if (a[0] < 0 || b[0] < 0) continue;
        ++stats.samples;
        stats.first_sum += double(a[0]) + a[1];
        stats.second_sum += double(b[0]) + b[1];
        // Each effective haplotype dosage fixes the overlap above one copy.
        // The remaining fractional overlap is estimated with the same model as hardcalls.
        for (int h = 0; h < 2; ++h) {
            const double x = a[h], y = b[h];
            stats.known += std::max(0.0, x + y - 1.0);
            stats.ambiguous += 0.5 - std::max(std::abs(x - 0.5), std::abs(y - 0.5));
        }
    }
    return stats;
}

// Stationary points of the haplotype likelihood solve a monic cubic. Compute
// all real roots so uncertain double heterozygotes can have multiple optima.
int real_roots(double b, double c, double d, double* roots) {
    const double offset = b / 3;
    const double p = (c - b * offset) / 3;
    const double q = (offset * (2 * offset * offset - c) + d) / 2;
    const double discriminant = q * q + p * p * p;
    if (discriminant > 0) {
        const double u = std::cbrt(-q - std::copysign(std::sqrt(discriminant), q));
        roots[0] = u - p / u - offset;
        return 1;
    }
    if (p >= 0) {
        roots[0] = -offset;
        return 1;
    }
    const double amplitude = 2 * std::sqrt(-p);
    const double theta = std::acos(std::max(-1.0, std::min(1.0, -q / std::sqrt(-p * p * p)))) / 3;
    constexpr double turn = 2.0943951023931954923;
    roots[0] = amplitude * std::cos(theta + turn) - offset;
    roots[1] = amplitude * std::cos(theta - turn) - offset;
    roots[2] = amplitude * std::cos(theta) - offset;
    return 3;
}

double likelihood(const double* known, double ambiguous, double x) {
    const double other = ambiguous - x;
    const double frequencies[] = {known[0] + x, known[1] + other, known[2] + other, known[3] + x};
    double result = ambiguous * std::log(frequencies[0] * frequencies[3] + frequencies[1] * frequencies[2]);
    for (int k = 0; k < 4; ++k) {
        if (known[k] > 0) result += known[k] * std::log(frequencies[k]);
    }
    return result;
}

double fit_ambiguous(const double* f, double k) {
    const double cis = f[0] * f[3];
    const double trans = f[1] * f[2];
    const double diagonal = f[0] + f[3];
    const double off_diagonal = f[1] + f[2];
    double solutions[3];
    const int n = real_roots(0.5 * (diagonal - off_diagonal - 3 * k),
                             0.5 * (cis + trans + k * (off_diagonal - diagonal + k)),
                             -0.5 * k * cis, solutions);
    constexpr double endpoint_epsilon = 1.0 / 4294967296;
    const auto clip = [k](double x) {
        if (x < endpoint_epsilon) return 0.0;
        if (x > k - endpoint_epsilon) return k;
        return x;
    };
    if (n == 1 && cis > 0 && trans > 0) return clip(solutions[0]);
    double best = 0;
    double best_likelihood = likelihood(f, k, 0);
    for (int i = 0; i <= n; ++i) {
        if (i < n && (solutions[i] < -endpoint_epsilon || solutions[i] > k + endpoint_epsilon)) continue;
        const double x = i == n ? k : clip(solutions[i]);
        if (x <= 0 || x > k) continue;
        const double value = likelihood(f, k, x);
        if (value > best_likelihood) {
            best = x;
            best_likelihood = value;
        }
    }
    return best;
}

bool exceeds_threshold(const PairStats& stats, double threshold) {
    if (!stats.samples) return false;
    const double inverse = 0.5 / stats.samples;
    const double k = stats.ambiguous * inverse;
    const double f[] = {std::max(0.0, std::fma(stats.first_sum + stats.second_sum - stats.known, -inverse, 1.0)),
                        (stats.second_sum - stats.known - stats.ambiguous) * inverse,
                        (stats.first_sum - stats.known - stats.ambiguous) * inverse, stats.known * inverse};
    const double first_ref = f[0] + f[1] + k;
    const double second_ref = f[0] + f[2] + k;
    constexpr double min_frequency = 1.0 / 140737488355328;
    if (std::min(std::min(first_ref, second_ref), std::min(1 - first_ref, 1 - second_ref)) < min_frequency) return false;
    const double independent = first_ref * second_ref;
    const double variance = independent * ((1 - first_ref) * (1 - second_ref));
    const double upper = std::max(std::abs(f[0] - independent), std::abs(f[0] + k - independent));
    if (upper * upper / variance < threshold) return false;
    const double solution = k ? fit_ambiguous(f, k) : 0;
    if (solution == 0 || solution == k) {
        // At a boundary the overlap is known exactly. Use allele counts to
        // avoid cancellation changing the decision when r² equals the cutoff.
        const long double first = stats.first_sum, second = stats.second_sum, total = 2.L * stats.samples;
        const long double overlap = stats.known + (solution == 0 ? 0 : stats.ambiguous);
        const long double cross = overlap * total - first * second;
        const long double scale = first * second * (total - first) * (total - second);
        return static_cast<double>(cross * cross / scale) > threshold;
    }
    const double covariance = f[0] + solution - independent;
    if (std::abs(covariance) < 8 * min_frequency) return false;
    return covariance * covariance / variance > threshold;
}

void assign(const Word* packed, const float* dosages, const uint8_t* has_dosage, const int64_t* pos,
            const int64_t* order, int64_t* owners, Py_ssize_t rank_size, Py_ssize_t stride,
            int planes, Py_ssize_t samples, Py_ssize_t start, Py_ssize_t end, int64_t radius, double threshold) {
    const bool dosage_mode = has_dosage && std::any_of(has_dosage + start, has_dosage + end,
                                                      [](uint8_t flag) { return flag != 0; });
    for (Py_ssize_t r = 0; r < rank_size; ++r) {
        const int64_t lead = order[r];
        if (owners[lead] >= 0) continue;
        owners[lead] = lead;
        const auto lower = std::lower_bound(pos + start, pos + lead, pos[lead] - radius);
        const auto upper = std::upper_bound(pos + lead, pos + end, pos[lead] + radius);
        const Word* lead_genotypes = packed + lead * stride;
        for (auto current = lower; current < upper; ++current) {
            const int64_t member = current - pos;
            if (owners[member] >= 0) continue;
            PairStats stats;
            const Word* member_genotypes = packed + member * stride;
            if (dosage_mode && (has_dosage[lead] || has_dosage[member])) {
                const float* a = has_dosage[lead] ? dosages + lead * samples * 2 : nullptr;
                const float* b = has_dosage[member] ? dosages + member * samples * 2 : nullptr;
                stats = dosage_stats(a, b, lead_genotypes, member_genotypes, samples);
            } else {
                stats = hardcall_stats(lead_genotypes, member_genotypes, stride, planes, dosage_mode);
            }
            if (exceeds_threshold(stats, threshold)) owners[member] = lead;
        }
    }
}

int packed_planes(Py_ssize_t stride, Py_ssize_t samples) {
    if (samples < 1 || samples > PY_SSIZE_T_MAX - 63) return 0;
    const auto words = (samples + 63) / 64;
    if (stride == words * unphased_planes) return unphased_planes;
    return stride == words * phased_planes ? phased_planes : 0;
}

PyObject* pack_py(PyObject*, PyObject* args) {
    PyObject *calls, *phase, *packed;
    if (!PyArg_ParseTuple(args, "OOO", &calls, &phase, &packed)) return nullptr;
    Buffer input, orientation, output;
    if (!input.get(calls, sizeof(int8_t), 2) || !output.get(packed, sizeof(Word), 2, true)) return nullptr;
    if (phase != Py_None && !orientation.get(phase, sizeof(int8_t), 2)) return nullptr;
    const auto rows = input.size(0), samples = input.size(1);
    const auto planes = packed_planes(output.size(1), samples);
    if (output.size(0) != rows || !planes ||
        (orientation.view.obj && (planes != phased_planes || orientation.size(0) != rows || orientation.size(1) != samples))) {
        PyErr_SetString(PyExc_ValueError, "Inconsistent clumping genotype buffers");
        return nullptr;
    }
    Py_BEGIN_ALLOW_THREADS
    pack_rows(input.data<int8_t>(), orientation.data<int8_t>(), output.data<Word>(), rows, samples, planes);
    Py_END_ALLOW_THREADS
    Py_RETURN_NONE;
}

PyObject* assign_py(PyObject*, PyObject* args) {
    PyObject *packed, *dosages, *flags, *positions, *order, *owners;
    Py_ssize_t samples, start, end;
    long long radius;
    double threshold;
    if (!PyArg_ParseTuple(args, "OOOOOOnnnLd", &packed, &dosages, &flags, &positions, &order, &owners,
                         &samples, &start, &end, &radius, &threshold)) return nullptr;
    Buffer geno, haps, has_dosage, pos, rank, assigned;
    if (!geno.get(packed, sizeof(Word), 2) || !pos.get(positions, sizeof(int64_t), 1) ||
        !rank.get(order, sizeof(int64_t), 1) || !assigned.get(owners, sizeof(int64_t), 1, true)) return nullptr;
    if (dosages != Py_None && (!haps.get(dosages, sizeof(float), 3) || !has_dosage.get(flags, sizeof(uint8_t), 1))) {
        return nullptr;
    }
    const auto rows = geno.size(0);
    const auto planes = packed_planes(geno.size(1), samples);
    if (!planes || pos.size(0) != rows || assigned.size(0) != rows ||
        start < 0 || end > rows || start > end || radius < 0 ||
        (haps.view.obj && (planes != phased_planes || haps.size(0) != rows || haps.size(1) != samples ||
                           haps.size(2) != 2 || has_dosage.size(0) != rows))) {
        PyErr_SetString(PyExc_ValueError, "Inconsistent clumping assignment buffers");
        return nullptr;
    }
    const int64_t* indexes = rank.data<int64_t>();
    for (Py_ssize_t i = 0; i < rank.size(0); ++i) {
        if (indexes[i] < start || indexes[i] >= end) {
            PyErr_SetString(PyExc_ValueError, "Clumping index candidate is outside its window group");
            return nullptr;
        }
    }
    Py_BEGIN_ALLOW_THREADS
    assign(geno.data<Word>(), haps.data<float>(), has_dosage.data<uint8_t>(), pos.data<int64_t>(), indexes,
           assigned.data<int64_t>(), rank.size(0), geno.size(1), planes, samples, start, end, radius, threshold);
    Py_END_ALLOW_THREADS
    Py_RETURN_NONE;
}

PyMethodDef methods[] = {
    {"pack", pack_py, METH_VARARGS, "Pack diploid hardcalls and phase into bit arrays."},
    {"assign", assign_py, METH_VARARGS, "Assign variants to clumps within a disjoint window group."},
    {nullptr, nullptr, 0, nullptr}
};
PyModuleDef module = {PyModuleDef_HEAD_INIT, "_clump_kernel", nullptr, -1, methods};
}  // namespace

PyMODINIT_FUNC PyInit__clump_kernel() { return PyModule_Create(&module); }
