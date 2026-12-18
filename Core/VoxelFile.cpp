/*
VoxelFile implementation -- see VoxelFile.h for what the modes do.
*/
#include "VoxelFile.h"

#include <map>
#include <memory>
#include <mutex>
#include <fstream>
#include <stdexcept>

#ifdef _WIN32
	#ifndef NOMINMAX
	#define NOMINMAX			// keep windows.h from defining min/max macros
	#endif
	#ifndef WIN32_LEAN_AND_MEAN
	#define WIN32_LEAN_AND_MEAN
	#endif
	#include <windows.h>
#else
	#include <sys/mman.h>		// mmap, munmap
	#include <sys/stat.h>		// fstat
	#include <fcntl.h>			// open
	#include <unistd.h>			// close
#endif

/******************************************************************************/
static VoxelFile::Mode &mode_store()
{
	static VoxelFile::Mode m = VoxelFile::Mapped;
	return m;
}

void VoxelFile::set_mode(Mode m) { mode_store() = m; }

VoxelFile::Mode VoxelFile::mode() { return mode_store(); }

const char *VoxelFile::mode_name(Mode m)
{
	switch (m)
	{
	case Mapped:   return "memory-mapped file";
	case Loaded:   return "whole file loaded into memory";
	case PerPoint: return "per-point file reads";
	}
	return "unknown";
}
/******************************************************************************/
const VoxelFile &VoxelFile::get(const std::string &fname)
{
	// Fast path: each thread remembers files it has already looked up, so the
	// shared lock below is only taken the first time a thread sees a file.
	// (Two files per run, so this map holds at most two entries.)
	thread_local std::map<std::string, const VoxelFile *> seen;
	auto s = seen.find(fname);
	if (s != seen.end()) return *s->second;

	// Shared cache of open files, one entry per file name, for the whole run.
	static std::mutex mtx;
	static std::map<std::string, std::unique_ptr<VoxelFile> > cache;

	const VoxelFile *vf = nullptr;
	{
		std::lock_guard<std::mutex> lock(mtx);	// released automatically, also on throw

		auto it = cache.find(fname);
		if (it == cache.end())
		{
			std::unique_ptr<VoxelFile> p(new VoxelFile(fname, mode()));
			it = cache.emplace(fname, std::move(p)).first;
		}
		vf = it->second.get();	// the object never moves, so this pointer stays valid
	}

	seen[fname] = vf;
	return *vf;
}
/******************************************************************************/
VoxelFile::VoxelFile(const std::string &fname, Mode m) : how(m)
{
	if (m == Loaded)
	{
		std::ifstream f(fname.c_str(), std::ifstream::in | std::ifstream::binary | std::ifstream::ate);
		if (!f) throw std::runtime_error("can't open " + fname);

		std::streamoff sz = f.tellg();
		if (sz <= 0) throw std::runtime_error("empty or unreadable file " + fname);
		len = (size_t)sz;
		f.seekg(0);

		try { loaded.resize(len); }
		catch (const std::bad_alloc &) {
			throw std::runtime_error("not enough memory to load " + fname
				+ " (try -read map)");
		}

		// read in 1 GB pieces: some platforms limit a single read call to < 2 GB
		const size_t chunk = (size_t)1 << 30;
		for (size_t pos = 0; pos < len; pos += chunk)
		{
			size_t n = (len - pos < chunk) ? (len - pos) : chunk;
			f.read(loaded.data() + pos, (std::streamsize)n);
			if (!f) throw std::runtime_error("read failed in " + fname);
		}

		ptr = loaded.data();
		return;
	}

	if (m != Mapped)
		throw std::runtime_error("VoxelFile used with per-point reads selected");

#ifdef _WIN32
	HANDLE hf = CreateFileA(fname.c_str(), GENERIC_READ, FILE_SHARE_READ, NULL,
		OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
	if (hf == INVALID_HANDLE_VALUE) throw std::runtime_error("can't open " + fname);
	hfile = hf;

	LARGE_INTEGER fsz;
	if (!GetFileSizeEx(hf, &fsz) || fsz.QuadPart <= 0)
		throw std::runtime_error("empty or unreadable file " + fname);
	len = (size_t)fsz.QuadPart;

	HANDLE hm = CreateFileMappingA(hf, NULL, PAGE_READONLY, 0, 0, NULL);
	if (hm == NULL) throw std::runtime_error("can't memory-map " + fname + " (try -read load or -read file)");
	hmap = hm;

	void *view = MapViewOfFile(hm, FILE_MAP_READ, 0, 0, 0);	// 0 length = whole file
	if (view == NULL) throw std::runtime_error("can't memory-map " + fname + " (try -read load or -read file)");
	ptr = static_cast<const char *>(view);
#else
	int fd = ::open(fname.c_str(), O_RDONLY);
	if (fd < 0) throw std::runtime_error("can't open " + fname);

	struct stat st;
	if (fstat(fd, &st) != 0 || st.st_size <= 0)
	{
		::close(fd);
		throw std::runtime_error("empty or unreadable file " + fname);
	}
	len = (size_t)st.st_size;

	void *view = mmap(nullptr, len, PROT_READ, MAP_SHARED, fd, 0);
	::close(fd);	// the mapping stays valid after the descriptor is closed
	if (view == MAP_FAILED)
		throw std::runtime_error("can't memory-map " + fname + " (try -read load or -read file)");
	ptr = static_cast<const char *>(view);
#endif
}
/******************************************************************************/
VoxelFile::~VoxelFile()
{
	if (how != Mapped) return;	// Loaded: the vector frees itself

#ifdef _WIN32
	if (ptr) UnmapViewOfFile(ptr);
	if (hmap) CloseHandle((HANDLE)hmap);
	if (hfile && hfile != INVALID_HANDLE_VALUE) CloseHandle((HANDLE)hfile);
#else
	if (ptr) munmap(const_cast<char *>(ptr), len);
#endif
}
/******************************************************************************/
