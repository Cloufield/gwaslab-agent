#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include <algorithm>
#include <cstdint>
#include <cstring>

namespace {
struct Buffer {
    Py_buffer view{};
    ~Buffer() { if (view.obj) PyBuffer_Release(&view); }

    bool array(PyObject* obj, int width, int ndim, int flags = PyBUF_C_CONTIGUOUS) {
        if (PyObject_GetBuffer(obj, &view, flags) < 0) return false;
        if (view.itemsize == width && view.ndim == ndim) return true;
        PyErr_SetString(PyExc_ValueError, "Unexpected packed BED buffer shape or item size");
        return false;
    }

    template<class T> T* data() const { return static_cast<T*>(view.buf); }
};

using Word = uint64_t;
constexpr auto interleaved = UINT64_C(0x5555555555555555);

Word little_endian_word(const uint8_t* bytes, Py_ssize_t count) {
#if defined(_WIN32) || (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__)
    if (count == 8) {
        Word word;
        std::memcpy(&word, bytes, sizeof(word));
        return word;
    }
#endif
    Word word = 0;
    for (Py_ssize_t i = 0; i < count; ++i) word |= Word(bytes[i]) << (i * 8);
    return word;
}

// Shift every other bit into a contiguous 32-bit mask.
Word compact_even(Word bits) {
    bits = (bits | bits >> 1) & UINT64_C(0x3333333333333333);
    bits = (bits | bits >> 2) & UINT64_C(0x0f0f0f0f0f0f0f0f);
    bits = (bits | bits >> 4) & UINT64_C(0x00ff00ff00ff00ff);
    bits = (bits | bits >> 8) & UINT64_C(0x0000ffff0000ffff);
    return (bits | bits >> 16) & UINT64_C(0xffffffff);
}

void add_words(Word genotypes, unsigned shift, Word* masks) {
    const Word low = genotypes & interleaved;
    const Word high = (genotypes >> 1) & interleaved;
    masks[0] |= compact_even((~low | high) & interleaved) << shift;
    masks[1] |= compact_even(~low & high) << shift;
    masks[2] |= compact_even(~(low | high) & interleaved) << shift;
}

void unpack_full_row(const uint8_t* row, Py_ssize_t samples, Word* out) {
    for (Py_ssize_t base = 0; base < samples; base += 64, out += 3) {
        const auto* source = row + base / 4;
        const auto count = std::min<Py_ssize_t>(64, samples - base);
        const auto bytes = (count + 3) / 4;
        out[0] = out[1] = out[2] = 0;
        add_words(little_endian_word(source, std::min<Py_ssize_t>(8, bytes)), 0, out);
        if (bytes > 8) add_words(little_endian_word(source + 8, bytes - 8), 32, out);
        if (count < 64) {
            const Word tail = (Word{1} << count) - 1;
            for (int i = 0; i < 3; ++i) out[i] &= tail;
        }
    }
}

void unpack_subset(const uint8_t* row, const uint32_t* samples, Py_ssize_t n, Word* out) {
    for (Py_ssize_t base = 0; base < n; base += 64, out += 3) {
        Word called = 0, het = 0, hom_a1 = 0;
        const auto count = std::min<Py_ssize_t>(64, n - base);
        for (Py_ssize_t i = 0; i < count; ++i) {
            const auto index = samples[base + i];
            const auto code = (row[index / 4] >> (2 * (index % 4))) & 3;
            called |= Word(code != 1) << i;
            het |= Word(code == 2) << i;
            hom_a1 |= Word(code == 0) << i;
        }
        out[0] = called;
        out[1] = het;
        out[2] = hom_a1;
    }
}

bool valid_indices(const Buffer& indices, Py_ssize_t count) {
    const auto* values = indices.data<uint32_t>();
    for (Py_ssize_t i = 0; i < indices.view.shape[0]; ++i) {
        if (values[i] >= count) {
            PyErr_SetString(PyExc_ValueError, "Packed BED selection is out of range");
            return false;
        }
    }
    return true;
}

PyObject* unpack(PyObject*, PyObject* args) {
    PyObject *mapping, *variants, *subset, *output;
    Py_ssize_t sample_count;
    if (!PyArg_ParseTuple(args, "OOOOn", &mapping, &variants, &subset, &output, &sample_count)) return nullptr;
    Buffer bed, indexes, samples, packed;
    if (!bed.array(mapping, 1, 1, PyBUF_SIMPLE) || !indexes.array(variants, sizeof(uint32_t), 1) ||
        !packed.array(output, sizeof(Word), 2, PyBUF_C_CONTIGUOUS | PyBUF_WRITABLE)) return nullptr;
    if (subset != Py_None && !samples.array(subset, sizeof(uint32_t), 1)) return nullptr;
    if (sample_count <= 0 || sample_count > PY_SSIZE_T_MAX - 63 || bed.view.len < 3 ||
        std::memcmp(bed.data<uint8_t>(), "\x6c\x1b\x01", 3) != 0) {
        PyErr_SetString(PyExc_ValueError, "Expected a variant-major PLINK BED file and positive sample count");
        return nullptr;
    }
    const auto row_bytes = (sample_count + 3) / 4;
    const auto selected = samples.view.obj ? samples.view.shape[0] : sample_count;
    const auto rows = indexes.view.shape[0];
    const auto stride = ((selected + 63) / 64) * 3;
    if ((bed.view.len - 3) % row_bytes || selected > sample_count || packed.view.shape[0] != rows ||
        packed.view.shape[1] != stride) {
        PyErr_SetString(PyExc_ValueError, "Packed BED dimensions disagree with the file or the sample selection");
        return nullptr;
    }
    if (!valid_indices(indexes, (bed.view.len - 3) / row_bytes) ||
        (samples.view.obj && !valid_indices(samples, sample_count))) return nullptr;
    const auto* payload = bed.data<uint8_t>() + 3;
    const auto* order = indexes.data<uint32_t>();
    auto* destination = packed.data<Word>();
    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t row = 0; row < rows; ++row) {
        const auto* source = payload + order[row] * row_bytes;
        if (samples.view.obj) unpack_subset(source, samples.data<uint32_t>(), selected, destination);
        else unpack_full_row(source, sample_count, destination);
        destination += stride;
    }
    Py_END_ALLOW_THREADS
    Py_RETURN_NONE;
}

PyMethodDef methods[] = {
    {"unpack", unpack, METH_VARARGS, "Read BED genotypes into called, heterozygous and A1-homozygous masks."},
    {nullptr, nullptr, 0, nullptr},
};
PyModuleDef module = {PyModuleDef_HEAD_INIT, "_packed_bed", nullptr, -1, methods};
}  // namespace

PyMODINIT_FUNC PyInit__packed_bed() { return PyModule_Create(&module); }
