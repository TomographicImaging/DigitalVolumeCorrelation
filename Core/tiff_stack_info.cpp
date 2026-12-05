// tiff_stack_info.cpp - see tiff_stack_info.h
#include "tiff_stack_info.h"

#include <fstream>
#include <map>
#include <regex>
#include <vector>

namespace {

struct Reader {
    std::ifstream f;
    bool big = false;
    uint64_t size = 0;

    bool read(uint64_t pos, void* dst, size_t n) {
        if (pos + n > size) return false;
        f.seekg(static_cast<std::streamoff>(pos));
        f.read(static_cast<char*>(dst), static_cast<std::streamsize>(n));
        return static_cast<bool>(f);
    }
    uint32_t get(const unsigned char* b, int n) const {   // n = 2 or 4, file byte order
        uint32_t v = 0;
        for (int i = 0; i < n; i++) v |= uint32_t(b[big ? n - 1 - i : i]) << (8 * i);
        return v;
    }
};

struct Ifd {
    std::map<uint16_t, std::vector<uint32_t>> num;  // SHORT / LONG tags
    std::string description;                        // tag 270
    uint32_t next = 0;
};

// Reads one IFD. Only SHORT, LONG and ASCII values are decoded; other tags are skipped.
bool readIfd(Reader& r, uint32_t pos, Ifd& ifd, std::string& err) {
    unsigned char b[12];
    if (!r.read(pos, b, 2)) { err = "IFD offset is outside the file"; return false; }
    uint32_t n = r.get(b, 2);
    for (uint32_t i = 0; i < n; i++) {
        if (!r.read(pos + 2 + 12ull * i, b, 12)) { err = "truncated IFD"; return false; }
        uint16_t tag = static_cast<uint16_t>(r.get(b, 2));
        uint16_t type = static_cast<uint16_t>(r.get(b + 2, 2));
        uint32_t count = r.get(b + 4, 4);
        int esize = (type == 3) ? 2 : (type == 4) ? 4 : (type == 2) ? 1 : 0;
        if (esize == 0 || count == 0) continue;
        uint64_t nbytes = uint64_t(esize) * count;
        std::vector<unsigned char> data(static_cast<size_t>(nbytes));
        if (nbytes <= 4) {
            std::copy(b + 8, b + 8 + nbytes, data.begin());   // value stored in the entry
        } else if (!r.read(r.get(b + 8, 4), data.data(), static_cast<size_t>(nbytes))) {
            err = "tag " + std::to_string(tag) + " points outside the file"; return false;
        }
        if (type == 2) {
            if (tag == 270) ifd.description.assign(data.begin(), data.end());
        } else {
            std::vector<uint32_t>& v = ifd.num[tag];
            for (uint32_t k = 0; k < count; k++) v.push_back(r.get(&data[size_t(k) * esize], esize));
        }
    }
    if (!r.read(pos + 2 + 12ull * n, b, 4)) { err = "truncated IFD"; return false; }
    ifd.next = r.get(b, 4);
    return true;
}

uint32_t tag1(const Ifd& ifd, uint16_t tag, uint32_t dflt) {
    auto it = ifd.num.find(tag);
    return (it == ifd.num.end() || it->second.empty()) ? dflt : it->second[0];
}

}  // namespace

bool readTiffStackInfo(const std::string& path, TiffStackInfo& info, std::string& err) {
    info = TiffStackInfo();
    Reader r;
    r.f.open(path, std::ios::binary);
    if (!r.f) { err = "cannot open " + path; return false; }
    r.f.seekg(0, std::ios::end);
    r.size = static_cast<uint64_t>(r.f.tellg());

    unsigned char h[8];
    if (!r.read(0, h, 8)) { err = "file too short for a TIFF header"; return false; }
    if (h[0] == 'I' && h[1] == 'I') r.big = false;
    else if (h[0] == 'M' && h[1] == 'M') r.big = true;
    else { err = "not a TIFF file"; return false; }
    uint32_t magic = r.get(h + 2, 2);
    if (magic == 43) { err = "BigTIFF is not supported"; return false; }
    if (magic != 42) { err = "not a TIFF file"; return false; }
    info.bigEndian = r.big;

    // ---- first page: everything is checked here
    Ifd first;
    if (!readIfd(r, r.get(h + 4, 4), first, err)) return false;
    uint32_t w = tag1(first, 256, 0), ht = tag1(first, 257, 0);
    if (w == 0 || ht == 0) { err = "missing image width or height"; return false; }
    const uint32_t bits = tag1(first, 258, 1);
    if (bits != 8 && bits != 16) {
        err = "unsupported bit depth (BitsPerSample " + std::to_string(bits) + "); 8-bit or 16-bit required";
        return false;
    }
    if (tag1(first, 277, 1) != 1) { err = "more than one sample per pixel (RGB or similar)"; return false; }
    if (tag1(first, 339, 1) != 1) { err = "not unsigned integer data (SampleFormat)"; return false; }
    if (tag1(first, 259, 1) != 1) { err = "compressed TIFF (Compression " + std::to_string(tag1(first, 259, 1)) + ")"; return false; }
    if (first.num.count(324)) { err = "tiled TIFF is not supported"; return false; }
    uint32_t photometric = tag1(first, 262, 1);
    if (photometric > 1) { err = "not a grayscale image (Photometric " + std::to_string(photometric) + ")"; return false; }
    info.invertedLut = (photometric == 0);

    auto so = first.num.find(273), sc = first.num.find(279);
    if (so == first.num.end() || sc == first.num.end() || so->second.size() != sc->second.size()) {
        err = "missing or inconsistent strip offsets"; return false;
    }
    const uint32_t bpv = bits / 8;                       // bytes per voxel
    const uint64_t slice = uint64_t(w) * ht * bpv;       // bytes per slice
    uint64_t sum = 0;
    for (size_t k = 0; k < so->second.size(); k++) {   // strips of slice 0 must be back to back
        if (so->second[k] != uint64_t(so->second[0]) + sum) { err = "slice 0 is not stored as one block"; return false; }
        sum += sc->second[k];
    }
    if (sum != slice) { err = "strip sizes do not add up to width x height x bytes per voxel"; return false; }
    info.offset = so->second[0];
    info.width = w;
    info.height = ht;
    info.bytesPerVoxel = bpv;

    // ---- remaining pages: same size, each slice directly after the previous one
    uint64_t pages = 1;
    uint32_t next = first.next;
    while (next != 0) {
        if (pages > 10000000) { err = "too many pages (loop in the page chain?)"; return false; }
        Ifd p;
        if (!readIfd(r, next, p, err)) return false;
        if (tag1(p, 256, 0) != w || tag1(p, 257, 0) != ht) {
            err = "page " + std::to_string(pages + 1) + " has a different size"; return false;
        }
        if (tag1(p, 259, 1) != 1 || tag1(p, 258, 1) != bits) {
            err = "page " + std::to_string(pages + 1) + " has a different data type or compression"; return false;
        }
        if (tag1(p, 273, 0) != info.offset + pages * slice) {
            err = "page " + std::to_string(pages + 1) + " is not directly after the previous slice"; return false;
        }
        pages++;
        next = p.next;
    }

    // ---- slice count; ImageJ's images=N covers stacks whose pages could not all be linked
    uint64_t ijImages = 0;
    std::smatch m;
    if (std::regex_search(first.description, m, std::regex("(^|\\n)images=(\\d+)"))) {
        ijImages = std::stoull(m[2].str());
    }
    uint64_t n = pages;
    if (ijImages > 0 && ijImages != pages) {
        if (pages == 1) {
            n = ijImages;
            info.countFromImageJ = true;
        } else {
            err = "ImageJ description says images=" + std::to_string(ijImages) + " but the file has " +
                  std::to_string(pages) + " pages";
            return false;
        }
    }
    if (info.offset + n * slice > r.size) {
        err = "file is too short for " + std::to_string(n) + " slices of " + std::to_string(w) + " x " +
              std::to_string(ht) + " x " + std::to_string(bits) + "-bit";
        return false;
    }
    info.nslices = static_cast<uint32_t>(n);
    return true;
}
