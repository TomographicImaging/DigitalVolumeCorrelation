// tiff_stack_info.h - locate the voxel block in an uncompressed 8-bit or 16-bit TIFF stack
// (as written by ImageJ/Fiji) so it can be read like a raw volume.
//
// Usage:
//   TiffStackInfo info;
//   std::string err;
//   if (!readTiffStackInfo("vol.tif", info, err)) { /* report err */ }
//   // voxel (x, y, z) starts at byte
//   //   info.offset + info.bytesPerVoxel * (x + info.width * (y + info.height * z))
//
// 16-bit values are stored in the FILE's byte order. ImageJ writes big-endian ("MM") TIFFs,
// unlike raw and .npy files from x86/ARM machines, which are little-endian. If
// info.bigEndian differs from the machine's byte order, swap each value after reading,
// e.g. with swapBytes16() below.
//
// Accepted: classic TIFF (II or MM), 8-bit or 16-bit unsigned, 1 sample per pixel,
// no compression, strips (not tiles), all slices the same size and type, slice data back
// to back with no gaps. Anything else is refused with a message in err.
//
// Slice count: taken from the chain of pages. ImageJ stacks over 4 GB can't link pages past
// the 4 GB mark, so the first page has no successor; the count then comes from ImageJ's
// "images=N" description, and the file size is checked to hold N slices.

#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <cstring>   // std::memcmp
#include <fstream>   // std::ifstream

struct TiffStackInfo {
    uint64_t offset = 0;        // byte offset of slice 0, voxel (0, 0)
    uint32_t width = 0;         // x, image columns
    uint32_t height = 0;        // y, image rows
    uint32_t nslices = 0;       // z
    uint32_t bytesPerVoxel = 1; // 1 = 8-bit, 2 = 16-bit unsigned
    bool bigEndian = false;     // file byte order; matters for 16-bit data
    bool invertedLut = false;   // Photometric = MinIsWhite: 0 means white
    bool countFromImageJ = false; // slice count taken from images=N, not from the page chain
};

bool readTiffStackInfo(const std::string& path, TiffStackInfo& info, std::string& err);

// True when this machine stores integers little-endian (x86, ARM including Apple silicon).
inline bool hostIsLittleEndian() {
    const uint16_t one = 1;
    return *reinterpret_cast<const unsigned char*>(&one) == 1;
}

// Reverses the byte order of n 16-bit values in place.
inline void swapBytes16(uint16_t* p, size_t n) {
    for (size_t i = 0; i < n; i++) p[i] = static_cast<uint16_t>((p[i] >> 8) | (p[i] << 8));
}

/******************************************************************************/
// True when two stacks have the same voxel format: dimensions, bit depth,
// byte order (16-bit only) and grey-value direction. The data offset is NOT
// compared: it depends on the header text and usually differs between files.
// If why is given, it receives the first difference found ("" when they match).
// useage
//std::string why;
//if (!sameVoxelFormat(refInfo, defInfo, &why))
//   error("reference and deformed volumes differ: " + why);

inline bool sameVoxelFormat(const TiffStackInfo& a, const TiffStackInfo& b,
                            std::string* why = nullptr) {
    std::string msg;
    if (a.width != b.width || a.height != b.height || a.nslices != b.nslices) {
        msg = "dimensions differ: " +
              std::to_string(a.width) + " x " + std::to_string(a.height) + " x " + std::to_string(a.nslices) +
              " vs " +
              std::to_string(b.width) + " x " + std::to_string(b.height) + " x " + std::to_string(b.nslices);
    } else if (a.bytesPerVoxel != b.bytesPerVoxel) {
        msg = "bit depth differs: " + std::to_string(8 * a.bytesPerVoxel) + "-bit vs " +
              std::to_string(8 * b.bytesPerVoxel) + "-bit";
    } else if (a.bytesPerVoxel > 1 && a.bigEndian != b.bigEndian) {
        msg = std::string("byte order differs: ") + (a.bigEndian ? "big" : "little") + "-endian vs " +
              (b.bigEndian ? "big" : "little") + "-endian";
    } else if (a.invertedLut != b.invertedLut) {
        msg = "grey values are inverted (MinIsWhite) in one stack only";
    }
    if (why) *why = msg;
    return msg.empty();
}

/******************************************************************************/
