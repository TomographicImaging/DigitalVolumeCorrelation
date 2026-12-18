/*
VoxelFile: whole-volume access to a voxel file, shared read-only by all threads.

Three ways for Interpolate::kernels() to get voxel data, chosen once per run
with the -read command-line option:

  Mapped   (-read map, default)
      The file is memory-mapped: the operating system makes the whole file
      appear as one large read-only array in memory. Nothing is read up front.
      The first time any thread touches part of the array, the OS reads that
      part (in pages of a few KB) from disk and keeps it in its file cache;
      later touches by any thread are ordinary memory reads, with no system
      call. When memory runs short the OS drops pages it can re-read later,
      so volumes larger than RAM still work. No RAM is reserved by this
      program: the pages live in the OS file cache.

  Loaded   (-read load)
      The whole file is read into this program's memory once, at the start of
      the run. Needs RAM for the full file (both volumes, doubled at 16-bit),
      and the up-front read takes time, but after that there is no OS
      involvement at all.

  PerPoint (-read file)
      The original reader: every interpolator opens the file and reads its own
      box. Kept as a fallback. VoxelFile is not used in this mode.

Both Mapped and Loaded present the file the same way (data() and size()), so
the box-copy code in kernels() is identical for the two.

Files are opened once and then cached by file name for the rest of the run.
Call get() for both volumes before the parallel loop starts so that any
problem (missing file, mapping failure, not enough memory) is reported once,
up front, rather than as a failure at every point.
*/
#ifndef VOXELFILE_H
#define VOXELFILE_H

#include <string>
#include <vector>
#include <cstddef>

class VoxelFile
{
public:
	enum Mode { Mapped, Loaded, PerPoint };

	// set once at start-up, before any threads run
	static void set_mode(Mode m);
	static Mode mode();
	static const char *mode_name(Mode m);

	// Returns the open file, opening (mapping or loading) it on first use.
	// Thread-safe. Throws std::runtime_error, with a message, on failure.
	static const VoxelFile &get(const std::string &fname);

	const char *data() const { return ptr; }
	size_t size() const { return len; }

	~VoxelFile();
	VoxelFile(const VoxelFile &) = delete;
	VoxelFile &operator=(const VoxelFile &) = delete;

private:
	VoxelFile(const std::string &fname, Mode m);

	const char *ptr = nullptr;	// start of the file's bytes (mapped or loaded)
	size_t len = 0;				// file size in bytes
	Mode how = Mapped;

	std::vector<char> loaded;	// storage for Loaded mode only

#ifdef _WIN32
	void *hfile = nullptr;		// Windows file and mapping handles (HANDLE)
	void *hmap = nullptr;
#endif
};

#endif
