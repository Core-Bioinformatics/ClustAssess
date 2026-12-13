#include <Rcpp.h>

#include <atomic>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0600
#elif _WIN32_WINNT < 0x0600
#undef _WIN32_WINNT
#define _WIN32_WINNT 0x0600
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace {

// Minimal standalone FIPS 180-4 SHA-256 for streaming file content identity.
class Sha256 {
public:
    Sha256() {
        state_[0] = 0x6a09e667U;
        state_[1] = 0xbb67ae85U;
        state_[2] = 0x3c6ef372U;
        state_[3] = 0xa54ff53aU;
        state_[4] = 0x510e527fU;
        state_[5] = 0x9b05688cU;
        state_[6] = 0x1f83d9abU;
        state_[7] = 0x5be0cd19U;
        bit_len_ = 0;
        buf_len_ = 0;
    }

    void update(const uint8_t* data, size_t len) {
        for (size_t i = 0; i < len; ++i) {
            buf_[buf_len_++] = data[i];
            if (buf_len_ == 64) {
                transform(buf_);
                bit_len_ += 512;
                buf_len_ = 0;
            }
        }
    }

    std::string hex_digest() {
        uint8_t pad[64];
        std::memcpy(pad, buf_, buf_len_);
        size_t i = buf_len_;
        uint64_t total_bits = bit_len_ + static_cast<uint64_t>(buf_len_) * 8ULL;

        pad[i++] = 0x80U;
        if (i > 56) {
            while (i < 64) pad[i++] = 0;
            transform(pad);
            i = 0;
        }
        while (i < 56) pad[i++] = 0;
        for (int b = 7; b >= 0; --b) {
            pad[56 + (7 - b)] = static_cast<uint8_t>((total_bits >> (b * 8)) & 0xffU);
        }
        transform(pad);

        char out[65];
        for (int j = 0; j < 8; ++j) {
            std::snprintf(out + j * 8, 9, "%08x", state_[j]);
        }
        out[64] = '\0';
        return std::string(out, 64);
    }

private:
    static inline uint32_t rotr(uint32_t x, uint32_t n) {
        return (x >> n) | (x << (32U - n));
    }

    void transform(const uint8_t block[64]) {
        static const uint32_t k[64] = {
            0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
            0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
            0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
            0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
            0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
            0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
            0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
            0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
            0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
            0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
            0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
            0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
            0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
            0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
            0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
            0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U
        };
        uint32_t w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = (static_cast<uint32_t>(block[i * 4]) << 24) |
                   (static_cast<uint32_t>(block[i * 4 + 1]) << 16) |
                   (static_cast<uint32_t>(block[i * 4 + 2]) << 8) |
                   static_cast<uint32_t>(block[i * 4 + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }

        uint32_t a = state_[0];
        uint32_t b = state_[1];
        uint32_t c = state_[2];
        uint32_t d = state_[3];
        uint32_t e = state_[4];
        uint32_t f = state_[5];
        uint32_t g = state_[6];
        uint32_t h = state_[7];

        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t temp1 = h + S1 + ch + k[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t temp2 = S0 + maj;

            h = g;
            g = f;
            f = e;
            e = d + temp1;
            d = c;
            c = b;
            b = a;
            a = temp1 + temp2;
        }

        state_[0] += a;
        state_[1] += b;
        state_[2] += c;
        state_[3] += d;
        state_[4] += e;
        state_[5] += f;
        state_[6] += g;
        state_[7] += h;
    }

    uint32_t state_[8];
    uint64_t bit_len_;
    uint8_t buf_[64];
    size_t buf_len_;
};

std::atomic<uint64_t> g_quarantine_seq{0};

std::string parent_dir_of(const std::string& path) {
    size_t pos = path.find_last_of("/\\");
    if (pos == std::string::npos) {
        return ".";
    }
    if (pos == 0) {
        return "/";
    }
    return path.substr(0, pos);
}

std::string resolve_quarantine_dir(const std::string& target_path, const std::string& quarantine_dir) {
    if (!quarantine_dir.empty()) {
#ifdef _WIN32
        DWORD attrs = GetFileAttributesA(quarantine_dir.c_str());
        if (attrs != INVALID_FILE_ATTRIBUTES && (attrs & FILE_ATTRIBUTE_DIRECTORY) != 0) {
            return quarantine_dir;
        }
#else
        struct stat st;
        if (lstat(quarantine_dir.c_str(), &st) == 0 && S_ISDIR(st.st_mode)) {
            return quarantine_dir;
        }
#endif
    }
    return parent_dir_of(target_path);
}

std::string make_quarantine_path(const std::string& target_path, const std::string& quarantine_dir) {
    std::string dir = resolve_quarantine_dir(target_path, quarantine_dir);
    uint64_t seq = ++g_quarantine_seq;
#ifdef _WIN32
    uint64_t pid = static_cast<uint64_t>(GetCurrentProcessId());
#else
    uint64_t pid = static_cast<uint64_t>(getpid());
#endif
    return dir + "/.ca_rb_" + std::to_string(pid) + "_" + std::to_string(seq);
}

std::string make_preserved_path(const std::string& orig_dst, uint64_t attempt) {
#ifdef _WIN32
    uint64_t pid = static_cast<uint64_t>(GetCurrentProcessId());
#else
    uint64_t pid = static_cast<uint64_t>(getpid());
#endif
    uint64_t tick = static_cast<uint64_t>(
        std::chrono::steady_clock::now().time_since_epoch().count()
    );
    uint64_t mix = (tick ^ (attempt * 11400714819323198485ULL));
    char hex[17];
    std::snprintf(hex, sizeof(hex), "%016llx", static_cast<unsigned long long>(mix));
    return orig_dst + ".preserved_" + std::to_string(pid) + "_" + std::to_string(attempt) + "_" + hex;
}

bool same_identity_prefix(const Rcpp::CharacterVector& a, const Rcpp::CharacterVector& b, R_xlen_t count) {
    if (a.size() < count || b.size() < count) {
        return false;
    }
    SEXP sa = a;
    SEXP sb = b;
    for (R_xlen_t i = 0; i < count; ++i) {
        SEXP ea = STRING_ELT(sa, i);
        SEXP eb = STRING_ELT(sb, i);
        if (ea == NA_STRING || eb == NA_STRING) {
            return false;
        }
        if (std::strcmp(CHAR(ea), CHAR(eb)) != 0) {
            return false;
        }
    }
    return true;
}

#ifdef _WIN32

struct ScopedHandle {
    HANDLE h;
    explicit ScopedHandle(HANDLE handle = INVALID_HANDLE_VALUE) : h(handle) {}
    ScopedHandle(const ScopedHandle&) = delete;
    ScopedHandle& operator=(const ScopedHandle&) = delete;
    bool valid() const { return h != INVALID_HANDLE_VALUE && h != NULL; }
    bool close_checked() {
        if (!valid()) {
            return true;
        }
        BOOL ok = CloseHandle(h);
        h = INVALID_HANDLE_VALUE;
        return ok != 0;
    }
    ~ScopedHandle() {
        if (valid()) {
            CloseHandle(h);
        }
    }
};

struct ExportDirLock {
    HANDLE mutex_handle;
    explicit ExportDirLock(HANDLE h = NULL) : mutex_handle(h) {}
    void unlock() {
        if (mutex_handle != NULL) {
            ReleaseMutex(mutex_handle);
            CloseHandle(mutex_handle);
            mutex_handle = NULL;
        }
    }
    ~ExportDirLock() {
        unlock();
    }
};

struct PinnedFileHandle {
    HANDLE h;
    explicit PinnedFileHandle(HANDLE handle = INVALID_HANDLE_VALUE) : h(handle) {}
    void release() {
        if (h != INVALID_HANDLE_VALUE && h != NULL) {
            CloseHandle(h);
            h = INVALID_HANDLE_VALUE;
        }
    }
    ~PinnedFileHandle() {
        release();
    }
};

std::string make_win_mutex_name(const std::string& path) {
    uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : path) {
        unsigned char lc = static_cast<unsigned char>(std::tolower(c));
        hash ^= static_cast<uint64_t>(lc);
        hash *= 1099511628211ULL;
    }
    char hex[17];
    std::snprintf(hex, sizeof(hex), "%016llx", static_cast<unsigned long long>(hash));
    return std::string("Local\\ClustAssess_ExportLock_") + hex;
}

Rcpp::CharacterVector format_win_identity(const BY_HANDLE_FILE_INFORMATION& info, const std::string& sha256_hex) {
    uint64_t idx = (static_cast<uint64_t>(info.nFileIndexHigh) << 32) |
        static_cast<uint64_t>(info.nFileIndexLow);
    uint64_t sz = (static_cast<uint64_t>(info.nFileSizeHigh) << 32) |
        static_cast<uint64_t>(info.nFileSizeLow);
    return Rcpp::CharacterVector::create(
        std::to_string(static_cast<uint64_t>(info.dwVolumeSerialNumber)),
        std::to_string(idx),
        std::to_string(sz),
        std::to_string(static_cast<uint64_t>(info.ftLastWriteTime.dwHighDateTime)),
        std::to_string(static_cast<uint64_t>(info.ftLastWriteTime.dwLowDateTime)),
        sha256_hex
    );
}

bool get_win_regular_identity(const std::string& path, BY_HANDLE_FILE_INFORMATION& info) {
    ScopedHandle h(CreateFileA(
        path.c_str(),
        0,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        OPEN_EXISTING,
        FILE_FLAG_OPEN_REPARSE_POINT,
        NULL
    ));
    if (!h.valid()) {
        return false;
    }
    BOOL ok = GetFileInformationByHandle(h.h, &info);
    if (!ok) {
        return false;
    }
    if ((info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0 ||
        (info.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0) {
        return false;
    }
    return true;
}

bool hash_win_handle(HANDLE h, uint64_t& n_bytes, std::string& sha256_hex) {
    if (h == INVALID_HANDLE_VALUE || h == NULL) {
        return false;
    }
    LARGE_INTEGER zero;
    zero.QuadPart = 0;
    if (!SetFilePointerEx(h, zero, NULL, FILE_BEGIN)) {
        return false;
    }
    Sha256 hasher;
    std::vector<uint8_t> buf(65536);
    uint64_t total = 0;
    while (true) {
        DWORD n_read = 0;
        if (!ReadFile(h, buf.data(), static_cast<DWORD>(buf.size()), &n_read, NULL)) {
            return false;
        }
        if (n_read == 0) {
            break;
        }
        hasher.update(buf.data(), static_cast<size_t>(n_read));
        total += static_cast<uint64_t>(n_read);
    }
    n_bytes = total;
    sha256_hex = hasher.hex_digest();
    return true;
}

bool hash_win_regular_file(const std::string& path, BY_HANDLE_FILE_INFORMATION& info, std::string& sha256_hex) {
    ScopedHandle h(CreateFileA(
        path.c_str(),
        GENERIC_READ,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        OPEN_EXISTING,
        FILE_FLAG_OPEN_REPARSE_POINT,
        NULL
    ));
    if (!h.valid()) {
        return false;
    }
    if (!GetFileInformationByHandle(h.h, &info)) {
        return false;
    }
    if ((info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0 ||
        (info.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0) {
        return false;
    }
    uint64_t n_bytes = 0;
    return hash_win_handle(h.h, n_bytes, sha256_hex);
}

bool same_win_file_index(const BY_HANDLE_FILE_INFORMATION& a, const BY_HANDLE_FILE_INFORMATION& b) {
    return a.dwVolumeSerialNumber == b.dwVolumeSerialNumber &&
        a.nFileIndexHigh == b.nFileIndexHigh &&
        a.nFileIndexLow == b.nFileIndexLow;
}

bool win_handle_matches_basename(HANDLE h, const std::string& path) {
    if (h == INVALID_HANDLE_VALUE || h == NULL) {
        return false;
    }
    size_t sep = path.find_last_of("/\\");
    std::string expected_base = (sep == std::string::npos) ? path : path.substr(sep + 1);
    if (expected_base.empty()) {
        return false;
    }
    std::vector<char> buf(sizeof(FILE_NAME_INFO) + 32768 * sizeof(WCHAR));
    if (!GetFileInformationByHandleEx(h, FileNameInfo, buf.data(), static_cast<DWORD>(buf.size()))) {
        return false;
    }
    const FILE_NAME_INFO* fni = reinterpret_cast<const FILE_NAME_INFO*>(buf.data());
    size_t n_wchars = static_cast<size_t>(fni->FileNameLength) / sizeof(WCHAR);
    if (n_wchars < expected_base.size()) {
        return false;
    }
    size_t start = n_wchars;
    while (start > 0 && fni->FileName[start - 1] != L'\\' && fni->FileName[start - 1] != L'/') {
        --start;
    }
    size_t base_len = n_wchars - start;
    if (base_len != expected_base.size()) {
        return false;
    }
    for (size_t i = 0; i < base_len; ++i) {
        WCHAR wc = fni->FileName[start + i];
        if (wc > 127) {
            return false;
        }
        unsigned char ac = static_cast<unsigned char>(std::tolower(static_cast<unsigned char>(wc)));
        unsigned char bc = static_cast<unsigned char>(std::tolower(static_cast<unsigned char>(expected_base[i])));
        if (ac != bc) {
            return false;
        }
    }
    return true;
}

void restore_or_preserve_unowned_win(const std::string& q_path, const std::string& orig_dst) {
    // MoveFileExA with flags=0 refuses to overwrite an existing destination.
    if (MoveFileExA(q_path.c_str(), orig_dst.c_str(), 0) != 0) {
        return;
    }
    for (uint64_t attempt = 1; attempt <= 1024; ++attempt) {
        std::string preserved = make_preserved_path(orig_dst, ++g_quarantine_seq);
        if (MoveFileExA(q_path.c_str(), preserved.c_str(), 0) != 0) {
            return;
        }
    }
}

void cleanup_pinned_win_copy(const std::string& dst,
                             const std::string& src,
                             const BY_HANDLE_FILE_INFORMATION& created_info,
                             uint64_t bytes_written,
                             const std::string& written_sha256,
                             HANDLE pin_h,
                             bool pin_readable) {
    BY_HANDLE_FILE_INFORMATION pre_info;
    bool pre_ok = false;
    if (get_win_regular_identity(dst, pre_info)) {
        pre_ok = same_win_file_index(pre_info, created_info);
    } else if (pin_h != INVALID_HANDLE_VALUE && pin_h != NULL) {
        pre_ok = GetFileInformationByHandle(pin_h, &pre_info) &&
            same_win_file_index(pre_info, created_info) &&
            win_handle_matches_basename(pin_h, dst);
    }
    if (!pre_ok) {
        return;
    }
    std::string q_path = make_quarantine_path(dst, parent_dir_of(src));
    if (MoveFileExA(dst.c_str(), q_path.c_str(), 0) == 0) {
        return;
    }
    BY_HANDLE_FILE_INFORMATION q_info;
    std::string q_sha;
    bool owned = false;
    if (hash_win_regular_file(q_path, q_info, q_sha)) {
        uint64_t q_sz = (static_cast<uint64_t>(q_info.nFileSizeHigh) << 32) |
            static_cast<uint64_t>(q_info.nFileSizeLow);
        owned = same_win_file_index(q_info, created_info) &&
            q_sz == bytes_written &&
            q_sha == written_sha256;
    } else if (pin_readable && pin_h != INVALID_HANDLE_VALUE && pin_h != NULL) {
        BY_HANDLE_FILE_INFORMATION pin_info;
        uint64_t h_bytes = 0;
        std::string h_sha;
        if (win_handle_matches_basename(pin_h, q_path) &&
            GetFileInformationByHandle(pin_h, &pin_info) &&
            same_win_file_index(pin_info, created_info) &&
            hash_win_handle(pin_h, h_bytes, h_sha) &&
            h_bytes == bytes_written &&
            h_sha == written_sha256) {
            owned = true;
        }
    }
    if (owned) {
        DeleteFileA(q_path.c_str());
    } else {
        restore_or_preserve_unowned_win(q_path, dst);
    }
}

#else

struct ScopedFd {
    int fd;
    explicit ScopedFd(int f = -1) : fd(f) {}
    ScopedFd(const ScopedFd&) = delete;
    ScopedFd& operator=(const ScopedFd&) = delete;
    bool valid() const { return fd >= 0; }
    bool close_checked() {
        if (fd < 0) {
            return true;
        }
        int rc = close(fd);
        fd = -1;
        return rc == 0;
    }
    ~ScopedFd() {
        if (fd >= 0) {
            close(fd);
        }
    }
};

struct ExportDirLock {
    int fd;
    explicit ExportDirLock(int f = -1) : fd(f) {}
    void unlock() {
        if (fd >= 0) {
            flock(fd, LOCK_UN);
            close(fd);
            fd = -1;
        }
    }
    ~ExportDirLock() {
        unlock();
    }
};

struct PinnedFileHandle {
    int fd;
    explicit PinnedFileHandle(int f = -1) : fd(f) {}
    void release() {
        if (fd >= 0) {
            close(fd);
            fd = -1;
        }
    }
    ~PinnedFileHandle() {
        release();
    }
};

Rcpp::CharacterVector format_posix_identity(const struct stat& st, const std::string& sha256_hex) {
    int64_t mtime_sec = static_cast<int64_t>(st.st_mtime);
    int64_t mtime_nsec = 0;
#if defined(__APPLE__)
    mtime_nsec = static_cast<int64_t>(st.st_mtimespec.tv_nsec);
#elif defined(_POSIX_C_SOURCE) || defined(__linux__)
    mtime_nsec = static_cast<int64_t>(st.st_mtim.tv_nsec);
#endif
    return Rcpp::CharacterVector::create(
        std::to_string(static_cast<uint64_t>(st.st_dev)),
        std::to_string(static_cast<uint64_t>(st.st_ino)),
        std::to_string(static_cast<uint64_t>(st.st_size)),
        std::to_string(mtime_sec),
        std::to_string(mtime_nsec),
        sha256_hex
    );
}

bool hash_posix_regular_file(const std::string& path, struct stat& st, std::string& sha256_hex) {
    int flags = O_RDONLY;
#ifdef O_NOFOLLOW
    flags |= O_NOFOLLOW;
#endif
    ScopedFd fd(open(path.c_str(), flags));
    if (!fd.valid()) {
        return false;
    }
    if (fstat(fd.fd, &st) != 0 || !S_ISREG(st.st_mode)) {
        return false;
    }
    Sha256 hasher;
    std::vector<uint8_t> buf(65536);
    while (true) {
        ssize_t n_read = read(fd.fd, buf.data(), buf.size());
        if (n_read < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (n_read == 0) break;
        hasher.update(buf.data(), static_cast<size_t>(n_read));
    }
    sha256_hex = hasher.hex_digest();
    return true;
}

bool hash_posix_fd(int fd, uint64_t& n_bytes, std::string& sha256_hex) {
    if (fd < 0 || lseek(fd, 0, SEEK_SET) != 0) {
        return false;
    }
    Sha256 hasher;
    std::vector<uint8_t> buf(65536);
    uint64_t total = 0;
    while (true) {
        ssize_t n_read = read(fd, buf.data(), buf.size());
        if (n_read < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (n_read == 0) break;
        hasher.update(buf.data(), static_cast<size_t>(n_read));
        total += static_cast<uint64_t>(n_read);
    }
    n_bytes = total;
    sha256_hex = hasher.hex_digest();
    return true;
}

bool exclusive_copy_raw_posix(const std::string& src, const std::string& dst, bool& existed) {
    existed = false;
    ScopedFd src_fd(open(src.c_str(), O_RDONLY));
    if (!src_fd.valid()) {
        return false;
    }
    ScopedFd dst_fd(open(dst.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666));
    if (!dst_fd.valid()) {
        if (errno == EEXIST || errno == EISDIR) {
            existed = true;
        }
        return false;
    }
    std::vector<char> buf(65536);
    while (true) {
        ssize_t n_read = read(src_fd.fd, buf.data(), buf.size());
        if (n_read < 0) {
            if (errno == EINTR) continue;
            return false;
        }
        if (n_read == 0) break;
        ssize_t offset = 0;
        while (offset < n_read) {
            ssize_t n_written = write(dst_fd.fd, buf.data() + offset, static_cast<size_t>(n_read - offset));
            if (n_written < 0) {
                if (errno == EINTR) continue;
                return false;
            }
            if (n_written == 0) return false;
            offset += n_written;
        }
    }
    return dst_fd.close_checked();
}

bool link_or_copy_nonclobber_posix(const std::string& q_path, const std::string& target, bool& existed) {
    existed = false;
    if (linkat(AT_FDCWD, q_path.c_str(), AT_FDCWD, target.c_str(), 0) == 0) {
        unlink(q_path.c_str());
        return true;
    }
    int err = errno;
    if (err == EEXIST || err == EISDIR) {
        existed = true;
        return false;
    }
    struct stat qst;
    if (lstat(q_path.c_str(), &qst) == 0 && S_ISREG(qst.st_mode)) {
        if (exclusive_copy_raw_posix(q_path, target, existed)) {
            unlink(q_path.c_str());
            return true;
        }
    }
    return false;
}

void restore_or_preserve_unowned_posix(const std::string& q_path, const std::string& orig_dst) {
    bool existed = false;
    if (link_or_copy_nonclobber_posix(q_path, orig_dst, existed)) {
        return;
    }
    for (uint64_t attempt = 1; attempt <= 1024; ++attempt) {
        std::string preserved = make_preserved_path(orig_dst, ++g_quarantine_seq);
        bool pres_existed = false;
        if (link_or_copy_nonclobber_posix(q_path, preserved, pres_existed)) {
            return;
        }
        if (!pres_existed) {
            struct stat pst;
            if (lstat(preserved.c_str(), &pst) != 0 && errno == ENOENT) {
                if (rename(q_path.c_str(), preserved.c_str()) == 0) {
                    return;
                }
            }
        }
    }
}

void cleanup_failed_copy_posix(const std::string& dst,
                               const std::string& src,
                               const struct stat& created_st,
                               uint64_t bytes_written,
                               const std::string& written_sha256,
                               int active_pin_fd) {
    struct stat pre_st;
    if (lstat(dst.c_str(), &pre_st) != 0 ||
        !S_ISREG(pre_st.st_mode) ||
        pre_st.st_dev != created_st.st_dev ||
        pre_st.st_ino != created_st.st_ino) {
        return;
    }
    std::string q_path;
    for (int attempt = 0; attempt < 64; ++attempt) {
        std::string cand = make_quarantine_path(dst, parent_dir_of(src));
        struct stat qcheck;
        if (lstat(cand.c_str(), &qcheck) != 0 && errno == ENOENT) {
            q_path = cand;
            break;
        }
    }
    if (q_path.empty() || rename(dst.c_str(), q_path.c_str()) != 0) {
        return;
    }
    struct stat q_st;
    std::string q_sha;
    bool owned = false;
    if (hash_posix_regular_file(q_path, q_st, q_sha)) {
        owned = (q_st.st_dev == created_st.st_dev &&
                 q_st.st_ino == created_st.st_ino &&
                 static_cast<uint64_t>(q_st.st_size) == bytes_written &&
                 q_sha == written_sha256);
    } else if (active_pin_fd >= 0 &&
               lstat(q_path.c_str(), &q_st) == 0 &&
               S_ISREG(q_st.st_mode) &&
               q_st.st_dev == created_st.st_dev &&
               q_st.st_ino == created_st.st_ino &&
               q_st.st_nlink == 1 &&
               static_cast<uint64_t>(q_st.st_size) == bytes_written) {
        uint64_t fd_bytes = 0;
        std::string fd_sha;
        if (hash_posix_fd(active_pin_fd, fd_bytes, fd_sha) &&
            fd_bytes == bytes_written &&
            fd_sha == written_sha256) {
            owned = true;
        }
    }
    if (owned) {
        unlink(q_path.c_str());
    } else {
        restore_or_preserve_unowned_posix(q_path, dst);
    }
}

#endif

} // namespace

// [[Rcpp::export]]
SEXP export_dir_lock_cpp(std::string dir_path) {
#ifdef _WIN32
    std::string mutex_name = make_win_mutex_name(dir_path);
    HANDLE h = CreateMutexA(NULL, FALSE, mutex_name.c_str());
    if (h == NULL) {
        Rcpp::stop("Failed to create export directory lock.");
    }
    DWORD wait_rc = WaitForSingleObject(h, INFINITE);
    if (wait_rc != WAIT_OBJECT_0 && wait_rc != WAIT_ABANDONED) {
        CloseHandle(h);
        Rcpp::stop("Failed to acquire export directory lock.");
    }
    return Rcpp::XPtr<ExportDirLock>(new ExportDirLock(h), true);
#else
    int dir_flags = O_RDONLY | O_DIRECTORY;
#ifdef O_CLOEXEC
    dir_flags |= O_CLOEXEC;
#endif
    int fd = open(dir_path.c_str(), dir_flags);
    if (fd < 0 && errno == EINVAL) {
        int fallback_flags = O_RDONLY;
#ifdef O_CLOEXEC
        fallback_flags |= O_CLOEXEC;
#endif
        fd = open(dir_path.c_str(), fallback_flags);
    }
    if (fd < 0) {
        Rcpp::stop("Failed to open export directory for locking.");
    }
    while (flock(fd, LOCK_EX) != 0) {
        if (errno != EINTR) {
            close(fd);
            Rcpp::stop("Failed to acquire export directory lock.");
        }
    }
    return Rcpp::XPtr<ExportDirLock>(new ExportDirLock(fd), true);
#endif
}

// [[Rcpp::export]]
void export_dir_unlock_cpp(SEXP lock_ptr) {
    if (Rf_isNull(lock_ptr)) {
        return;
    }
    Rcpp::XPtr<ExportDirLock> ptr(lock_ptr);
    if (ptr) {
        ptr->unlock();
    }
}

// [[Rcpp::export]]
void release_pinned_file_cpp(SEXP pin_ptr) {
    if (Rf_isNull(pin_ptr)) {
        return;
    }
    Rcpp::XPtr<PinnedFileHandle> ptr(pin_ptr);
    if (ptr) {
        ptr->release();
    }
}

// [[Rcpp::export]]
Rcpp::CharacterVector file_identity_cpp(std::string path) {
#ifdef _WIN32
    BY_HANDLE_FILE_INFORMATION info;
    std::string sha256_hex;
    if (!hash_win_regular_file(path, info, sha256_hex)) {
        return Rcpp::CharacterVector(0);
    }
    return format_win_identity(info, sha256_hex);
#else
    struct stat st;
    std::string sha256_hex;
    if (!hash_posix_regular_file(path, st, sha256_hex)) {
        return Rcpp::CharacterVector(0);
    }
    return format_posix_identity(st, sha256_hex);
#endif
}

// [[Rcpp::export]]
Rcpp::List pin_file_cpp(std::string path, SEXP expected_id = R_NilValue) {
    const bool has_expected = !Rf_isNull(expected_id);
    Rcpp::CharacterVector exp_vec;
    if (has_expected) {
        if (TYPEOF(expected_id) != STRSXP) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Invalid expected file identity."
            );
        }
        exp_vec = Rcpp::CharacterVector(expected_id);
        if (exp_vec.size() != 6) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Invalid expected file identity."
            );
        }
    }
#ifdef _WIN32
    ScopedHandle h(CreateFileA(
        path.c_str(),
        GENERIC_READ,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        OPEN_EXISTING,
        FILE_FLAG_OPEN_REPARSE_POINT,
        NULL
    ));
    if (!h.valid()) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Cannot open file for pinning."
        );
    }
    BY_HANDLE_FILE_INFORMATION info;
    if (!GetFileInformationByHandle(h.h, &info) ||
        (info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0 ||
        (info.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Target path is not a regular file."
        );
    }
    if (has_expected) {
        if (!same_identity_prefix(format_win_identity(info, ""), exp_vec, 5)) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Target file does not match expected identity."
            );
        }
        HANDLE pin_out = h.h;
        h.h = INVALID_HANDLE_VALUE;
        return Rcpp::List::create(
            Rcpp::Named("status") = "ok",
            Rcpp::Named("id") = exp_vec,
            Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
        );
    }
    uint64_t n_bytes = 0;
    std::string sha256_hex;
    if (!hash_win_handle(h.h, n_bytes, sha256_hex)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Failed to hash file while pinning."
        );
    }
    HANDLE pin_out = h.h;
    h.h = INVALID_HANDLE_VALUE;
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("id") = format_win_identity(info, sha256_hex),
        Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
    );
#else
    int flags = O_RDONLY;
#ifdef O_NOFOLLOW
    flags |= O_NOFOLLOW;
#endif
#ifdef O_CLOEXEC
    flags |= O_CLOEXEC;
#endif
    ScopedFd fd(open(path.c_str(), flags));
    if (!fd.valid()) {
        int err = errno;
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = std::string(std::strerror(err))
        );
    }
    struct stat st;
    if (fstat(fd.fd, &st) != 0 || !S_ISREG(st.st_mode)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Target path is not a regular file."
        );
    }
    if (has_expected) {
        if (!same_identity_prefix(format_posix_identity(st, ""), exp_vec, 5)) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Target file does not match expected identity."
            );
        }
        int pin_out = fd.fd;
        fd.fd = -1;
        return Rcpp::List::create(
            Rcpp::Named("status") = "ok",
            Rcpp::Named("id") = exp_vec,
            Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
        );
    }
    uint64_t n_bytes = 0;
    std::string sha256_hex;
    if (!hash_posix_fd(fd.fd, n_bytes, sha256_hex)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Failed to hash file while pinning."
        );
    }
    int pin_out = fd.fd;
    fd.fd = -1;
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("id") = format_posix_identity(st, sha256_hex),
        Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
    );
#endif
}

// [[Rcpp::export]]
Rcpp::List verify_hardlink_pin_cpp(std::string dst,
                                   Rcpp::CharacterVector expected_id,
                                   SEXP src_pin_ptr) {
    if (expected_id.size() != 6 ||
        Rf_isNull(src_pin_ptr) ||
        TYPEOF(src_pin_ptr) != EXTPTRSXP) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Invalid expected identity or source pin."
        );
    }
    Rcpp::XPtr<PinnedFileHandle> src_xptr(src_pin_ptr);
#ifdef _WIN32
    if (!src_xptr || src_xptr->h == INVALID_HANDLE_VALUE || src_xptr->h == NULL) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Source pin handle is not live."
        );
    }
    BY_HANDLE_FILE_INFORMATION src_info;
    if (!GetFileInformationByHandle(src_xptr->h, &src_info)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Failed to query source pin identity."
        );
    }
    ScopedHandle dst_h(CreateFileA(
        dst.c_str(),
        GENERIC_READ,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        OPEN_EXISTING,
        FILE_FLAG_OPEN_REPARSE_POINT,
        NULL
    ));
    bool swapped_slot = false;
    if (!dst_h.valid()) {
        DWORD err = GetLastError();
        if (err == ERROR_FILE_NOT_FOUND || err == ERROR_PATH_NOT_FOUND) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Destination hard link missing."
            );
        }
        // Release src_pin inside C++ to reuse its handle slot when the process
        // has zero remaining free handles (`src` remains linked in stage_dir,
        // preventing file-ID reuse during the immediate reopen).
        src_xptr->release();
        swapped_slot = true;
        dst_h.h = CreateFileA(
            dst.c_str(),
            GENERIC_READ,
            FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
            NULL,
            OPEN_EXISTING,
            FILE_FLAG_OPEN_REPARSE_POINT,
            NULL
        );
        if (!dst_h.valid()) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Cannot open destination hard link for pinning."
            );
        }
    }
    BY_HANDLE_FILE_INFORMATION dst_info;
    if (!GetFileInformationByHandle(dst_h.h, &dst_info) ||
        (dst_info.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0 ||
        (dst_info.dwFileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0 ||
        !same_win_file_index(dst_info, src_info) ||
        !same_identity_prefix(format_win_identity(dst_info, ""), expected_id, 5)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Destination hard link identity mismatch."
        );
    }
    if (swapped_slot) {
        uint64_t n_bytes = 0;
        std::string sha256_hex;
        uint64_t dst_sz = (static_cast<uint64_t>(dst_info.nFileSizeHigh) << 32) |
            static_cast<uint64_t>(dst_info.nFileSizeLow);
        if (!hash_win_handle(dst_h.h, n_bytes, sha256_hex) ||
            n_bytes != dst_sz ||
            !same_identity_prefix(format_win_identity(dst_info, sha256_hex), expected_id, 6)) {
            return Rcpp::List::create(
                Rcpp::Named("status") = "error",
                Rcpp::Named("message") = "Destination hard link content mismatch."
            );
        }
    }
    HANDLE pin_out = dst_h.h;
    dst_h.h = INVALID_HANDLE_VALUE;
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
    );
#else
    if (!src_xptr || src_xptr->fd < 0) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Source pin descriptor is not live."
        );
    }
    struct stat dst_st;
    if (lstat(dst.c_str(), &dst_st) != 0 || !S_ISREG(dst_st.st_mode)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Destination hard link missing or not regular."
        );
    }
    struct stat pin_st;
    if (fstat(src_xptr->fd, &pin_st) != 0 ||
        dst_st.st_dev != pin_st.st_dev ||
        dst_st.st_ino != pin_st.st_ino ||
        !same_identity_prefix(format_posix_identity(dst_st, ""), expected_id, 5)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Destination hard link identity mismatch."
        );
    }
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("pin") = src_pin_ptr
    );
#endif
}

// [[Rcpp::export]]
Rcpp::List exclusive_copy_file_cpp(std::string src, std::string dst) {
#ifdef _WIN32
    ScopedHandle h_src(CreateFileA(
        src.c_str(),
        GENERIC_READ,
        FILE_SHARE_READ,
        NULL,
        OPEN_EXISTING,
        FILE_ATTRIBUTE_NORMAL,
        NULL
    ));
    if (!h_src.valid()) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Cannot open staged source file."
        );
    }
    ScopedHandle h_dst(CreateFileA(
        dst.c_str(),
        GENERIC_READ | GENERIC_WRITE | DELETE,
        FILE_SHARE_READ,
        NULL,
        CREATE_NEW,
        FILE_ATTRIBUTE_NORMAL,
        NULL
    ));
    if (!h_dst.valid()) {
        DWORD err = GetLastError();
        if (err == ERROR_FILE_EXISTS || err == ERROR_ALREADY_EXISTS) {
            return Rcpp::List::create(Rcpp::Named("status") = "exists");
        }
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Cannot exclusively create destination file."
        );
    }
    BY_HANDLE_FILE_INFORMATION created_info;
    BOOL have_created = GetFileInformationByHandle(h_dst.h, &created_info);

    Sha256 hasher;
    std::vector<uint8_t> buf(65536);
    uint64_t bytes_written = 0;
    bool copy_ok = true;
    while (true) {
        DWORD n_read = 0;
        if (!ReadFile(h_src.h, buf.data(), static_cast<DWORD>(buf.size()), &n_read, NULL)) {
            copy_ok = false;
            break;
        }
        if (n_read == 0) {
            break;
        }
        DWORD offset = 0;
        while (offset < n_read) {
            DWORD n_written = 0;
            if (!WriteFile(h_dst.h, buf.data() + offset, n_read - offset, &n_written, NULL) || n_written == 0) {
                copy_ok = false;
                break;
            }
            hasher.update(buf.data() + offset, static_cast<size_t>(n_written));
            bytes_written += static_cast<uint64_t>(n_written);
            offset += n_written;
        }
        if (!copy_ok) {
            break;
        }
    }
    std::string written_sha256 = hasher.hex_digest();
    h_src.close_checked();

    // Acquire and verify a live GENERIC_READ shareable pin handle before closing
    // h_dst (which shares FILE_SHARE_READ only, blocking all external writes and
    // deletes). A live readable pin keeps the file ID pinned and allows handle-
    // backed SHA-256 verification during rollback without opening new handles.
    HANDLE raw_pin = CreateFileA(
        dst.c_str(),
        GENERIC_READ,
        FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
        NULL,
        OPEN_EXISTING,
        FILE_FLAG_OPEN_REPARSE_POINT,
        NULL
    );
    ScopedHandle pin_guard(raw_pin);
    bool pin_verified = false;
    if (pin_guard.valid() && have_created) {
        BY_HANDLE_FILE_INFORMATION pin_info;
        if (GetFileInformationByHandle(pin_guard.h, &pin_info) &&
            same_win_file_index(pin_info, created_info)) {
            pin_verified = true;
        } else {
            pin_guard.close_checked();
        }
    }

    if (!copy_ok || !have_created || !pin_verified) {
        // Keep h_dst open (FILE_SHARE_READ only, DELETE access) and attempt
        // handle-based FileDispositionInfo deletion first; this works even when
        // !have_created because h_dst is the exclusive CREATE_NEW file object.
        bool deleted_via_handle = false;
        uint64_t cur_bytes = 0;
        std::string cur_sha;
        bool id_ok = true;
        if (have_created) {
            BY_HANDLE_FILE_INFORMATION cur_info;
            id_ok = GetFileInformationByHandle(h_dst.h, &cur_info) &&
                same_win_file_index(cur_info, created_info);
        }
        if (id_ok &&
            hash_win_handle(h_dst.h, cur_bytes, cur_sha) &&
            cur_bytes == bytes_written &&
            cur_sha == written_sha256) {
            FILE_DISPOSITION_INFO disp;
            disp.DeleteFile = TRUE;
            if (SetFileInformationByHandle(h_dst.h, FileDispositionInfo, &disp, sizeof(disp)) != 0) {
                deleted_via_handle = true;
            }
        }
        if (!deleted_via_handle && !have_created) {
            have_created = GetFileInformationByHandle(h_dst.h, &created_info);
        }
        if (!deleted_via_handle && have_created) {
            // If FileDispositionInfo was rejected by the filesystem driver,
            // fall back to quarantined deletion ONLY while holding a verified
            // pin handle acquired BEFORE closing h_dst (never unpinned).
            ScopedHandle meta_pin;
            HANDLE active_pin = INVALID_HANDLE_VALUE;
            bool active_readable = false;
            if (pin_verified) {
                active_pin = pin_guard.h;
                active_readable = true;
            } else {
                HANDLE raw_meta = CreateFileA(
                    dst.c_str(),
                    0,
                    FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                    NULL,
                    OPEN_EXISTING,
                    FILE_FLAG_OPEN_REPARSE_POINT,
                    NULL
                );
                meta_pin.h = raw_meta;
                BY_HANDLE_FILE_INFORMATION meta_info;
                if (meta_pin.valid() &&
                    GetFileInformationByHandle(meta_pin.h, &meta_info) &&
                    same_win_file_index(meta_info, created_info)) {
                    active_pin = meta_pin.h;
                }
            }
            if (active_pin != INVALID_HANDLE_VALUE) {
                h_dst.close_checked();
                cleanup_pinned_win_copy(
                    dst, src, created_info, bytes_written, written_sha256,
                    active_pin, active_readable
                );
            }
        }
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = !pin_verified
                ? "Failed to pin copied destination file."
                : "Failed while copying staged file."
        );
    }

    bool close_dst_ok = h_dst.close_checked();

    BY_HANDLE_FILE_INFORMATION final_info;
    bool have_final = close_dst_ok &&
        GetFileInformationByHandle(pin_guard.h, &final_info) &&
        same_win_file_index(final_info, created_info);

    if (!close_dst_ok || !have_final) {
        // pin_guard remains open with GENERIC_READ, keeping created_info's file
        // ID pinned and allowing zero-extra-handle SHA-256 verification.
        cleanup_pinned_win_copy(
            dst, src, created_info, bytes_written, written_sha256,
            pin_guard.h, true
        );
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Failed while finalizing copied staged file."
        );
    }

    DeleteFileA(src.c_str());
    HANDLE pin_out = pin_guard.h;
    pin_guard.h = INVALID_HANDLE_VALUE;
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("id") = format_win_identity(final_info, written_sha256),
        Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
    );
#else
    ScopedFd src_fd(open(src.c_str(), O_RDONLY));
    if (!src_fd.valid()) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Cannot open staged source file."
        );
    }
    struct stat src_st;
    if (fstat(src_fd.fd, &src_st) != 0 || !S_ISREG(src_st.st_mode)) {
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Staged source path is not a regular file."
        );
    }

    ScopedFd dst_fd(open(dst.c_str(), O_RDWR | O_CREAT | O_EXCL, 0666));
    if (!dst_fd.valid()) {
        int err = errno;
        if (err == EEXIST || err == EISDIR) {
            return Rcpp::List::create(Rcpp::Named("status") = "exists");
        }
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = std::string(std::strerror(err))
        );
    }

    struct stat created_st;
    bool have_created = (fstat(dst_fd.fd, &created_st) == 0);

    Sha256 hasher;
    std::vector<uint8_t> buf(65536);
    uint64_t bytes_written = 0;
    bool copy_ok = true;
    while (true) {
        ssize_t n_read = read(src_fd.fd, buf.data(), buf.size());
        if (n_read < 0) {
            if (errno == EINTR) {
                continue;
            }
            copy_ok = false;
            break;
        }
        if (n_read == 0) {
            break;
        }
        ssize_t offset = 0;
        while (offset < n_read) {
            ssize_t n_written = write(dst_fd.fd, buf.data() + offset, static_cast<size_t>(n_read - offset));
            if (n_written < 0) {
                if (errno == EINTR) {
                    continue;
                }
                copy_ok = false;
                break;
            }
            if (n_written == 0) {
                copy_ok = false;
                break;
            }
            hasher.update(buf.data() + offset, static_cast<size_t>(n_written));
            bytes_written += static_cast<uint64_t>(n_written);
            offset += n_written;
        }
        if (!copy_ok) {
            break;
        }
    }
    std::string written_sha256 = hasher.hex_digest();
    src_fd.close_checked();

    // Open and verify a live read-only pin descriptor while dst_fd is still
    // open so the OS cannot recycle this inode before commit or rollback
    // completes. A verified live pin is mandatory for copy publication.
    int pin_flags = O_RDONLY;
#ifdef O_NOFOLLOW
    pin_flags |= O_NOFOLLOW;
#endif
#ifdef O_CLOEXEC
    pin_flags |= O_CLOEXEC;
#endif
    ScopedFd pin_fd(open(dst.c_str(), pin_flags));
    bool pin_verified = false;
    if (pin_fd.valid() && have_created) {
        struct stat pin_st;
        if (fstat(pin_fd.fd, &pin_st) == 0 &&
            pin_st.st_dev == created_st.st_dev &&
            pin_st.st_ino == created_st.st_ino) {
            pin_verified = true;
        } else {
            pin_fd.close_checked();
        }
    }

    if (!copy_ok || !have_created || !pin_verified) {
        if (have_created) {
            // dst_fd is still open (O_RDWR), keeping created_st pinned and
            // allowing fd-backed SHA-256 verification even under EACCES/EMFILE.
            cleanup_failed_copy_posix(dst, src, created_st, bytes_written, written_sha256, dst_fd.fd);
        }
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = !pin_verified
                ? "Failed to pin copied destination file."
                : "Failed while copying staged file."
        );
    }

    bool close_dst_ok = dst_fd.close_checked();
    struct stat final_st;
    bool have_final = close_dst_ok && (fstat(pin_fd.fd, &final_st) == 0);

    if (!close_dst_ok || !have_final) {
        // pin_fd is still open (O_RDONLY), keeping created_st pinned.
        cleanup_failed_copy_posix(dst, src, created_st, bytes_written, written_sha256, pin_fd.fd);
        return Rcpp::List::create(
            Rcpp::Named("status") = "error",
            Rcpp::Named("message") = "Failed while finalizing copied staged file."
        );
    }

    unlink(src.c_str());
    int pin_out = pin_fd.fd;
    pin_fd.fd = -1;
    return Rcpp::List::create(
        Rcpp::Named("status") = "ok",
        Rcpp::Named("id") = format_posix_identity(final_st, written_sha256),
        Rcpp::Named("pin") = SEXP(Rcpp::XPtr<PinnedFileHandle>(new PinnedFileHandle(pin_out), true))
    );
#endif
}

// [[Rcpp::export]]
bool unlink_if_same_file_cpp(std::string path,
                             Rcpp::CharacterVector expected_id,
                             std::string quarantine_dir = "",
                             SEXP pin_ptr = R_NilValue) {
    if (expected_id.size() != 6) {
        return false;
    }
#ifdef _WIN32
    HANDLE pin_h = INVALID_HANDLE_VALUE;
    if (!Rf_isNull(pin_ptr) && TYPEOF(pin_ptr) == EXTPTRSXP) {
        Rcpp::XPtr<PinnedFileHandle> pin_xptr(pin_ptr);
        if (pin_xptr && pin_xptr->h != INVALID_HANDLE_VALUE && pin_xptr->h != NULL) {
            pin_h = pin_xptr->h;
        }
    }
    BY_HANDLE_FILE_INFORMATION pre_info;
    bool pre_ok = false;
    if (get_win_regular_identity(path, pre_info)) {
        pre_ok = same_identity_prefix(format_win_identity(pre_info, ""), expected_id, 5);
    } else if (pin_h != INVALID_HANDLE_VALUE) {
        pre_ok = GetFileInformationByHandle(pin_h, &pre_info) &&
            same_identity_prefix(format_win_identity(pre_info, ""), expected_id, 5) &&
            win_handle_matches_basename(pin_h, path);
    }
    if (!pre_ok) {
        return false;
    }
    std::string q_path = make_quarantine_path(path, quarantine_dir);
    if (MoveFileExA(path.c_str(), q_path.c_str(), 0) == 0) {
        return false;
    }
    BY_HANDLE_FILE_INFORMATION q_info;
    std::string q_sha;
    bool owned = false;
    if (hash_win_regular_file(q_path, q_info, q_sha)) {
        owned = same_identity_prefix(format_win_identity(q_info, q_sha), expected_id, 6);
    } else if (pin_h != INVALID_HANDLE_VALUE) {
        BY_HANDLE_FILE_INFORMATION pin_info;
        uint64_t h_bytes = 0;
        std::string h_sha;
        bool q_matches_pin = false;
        if (get_win_regular_identity(q_path, q_info)) {
            q_matches_pin = GetFileInformationByHandle(pin_h, &pin_info) &&
                same_win_file_index(q_info, pin_info);
        } else if (GetFileInformationByHandle(pin_h, &pin_info) &&
                   win_handle_matches_basename(pin_h, q_path)) {
            q_info = pin_info;
            q_matches_pin = true;
        }
        if (q_matches_pin &&
            same_identity_prefix(format_win_identity(q_info, ""), expected_id, 5) &&
            hash_win_handle(pin_h, h_bytes, h_sha)) {
            uint64_t q_sz = (static_cast<uint64_t>(q_info.nFileSizeHigh) << 32) |
                static_cast<uint64_t>(q_info.nFileSizeLow);
            if (h_bytes == q_sz &&
                same_identity_prefix(format_win_identity(q_info, h_sha), expected_id, 6)) {
                owned = true;
            }
        }
    }
    if (owned) {
        return DeleteFileA(q_path.c_str()) != 0;
    }
    restore_or_preserve_unowned_win(q_path, path);
    return false;
#else
    struct stat pre_st;
    if (lstat(path.c_str(), &pre_st) != 0 || !S_ISREG(pre_st.st_mode)) {
        return false;
    }
    if (!same_identity_prefix(format_posix_identity(pre_st, ""), expected_id, 5)) {
        return false;
    }
    std::string q_path;
    for (int attempt = 0; attempt < 64; ++attempt) {
        std::string cand = make_quarantine_path(path, quarantine_dir);
        struct stat qcheck;
        if (lstat(cand.c_str(), &qcheck) != 0 && errno == ENOENT) {
            q_path = cand;
            break;
        }
    }
    if (q_path.empty()) {
        return false;
    }
    if (rename(path.c_str(), q_path.c_str()) != 0) {
        return false;
    }
    struct stat q_st;
    std::string q_sha;
    bool owned = false;
    if (hash_posix_regular_file(q_path, q_st, q_sha)) {
        owned = same_identity_prefix(format_posix_identity(q_st, q_sha), expected_id, 6);
    } else if (!Rf_isNull(pin_ptr) && TYPEOF(pin_ptr) == EXTPTRSXP) {
        Rcpp::XPtr<PinnedFileHandle> pin_xptr(pin_ptr);
        if (pin_xptr && pin_xptr->fd >= 0) {
            struct stat pin_st;
            uint64_t fd_bytes = 0;
            std::string fd_sha;
            if (lstat(q_path.c_str(), &q_st) == 0 &&
                S_ISREG(q_st.st_mode) &&
                fstat(pin_xptr->fd, &pin_st) == 0 &&
                q_st.st_dev == pin_st.st_dev &&
                q_st.st_ino == pin_st.st_ino &&
                same_identity_prefix(format_posix_identity(q_st, ""), expected_id, 5) &&
                hash_posix_fd(pin_xptr->fd, fd_bytes, fd_sha) &&
                fd_bytes == static_cast<uint64_t>(q_st.st_size) &&
                same_identity_prefix(format_posix_identity(q_st, fd_sha), expected_id, 6)) {
                owned = true;
            }
        }
    }
    if (owned) {
        return unlink(q_path.c_str()) == 0;
    }
    // An independent writer replaced or modified `path` (including same-inode
    // recreation or in-place overwrite): restore without clobbering any newer
    // file, or preserve alongside if occupied.
    restore_or_preserve_unowned_posix(q_path, path);
    return false;
#endif
}

// [[Rcpp::export]]
bool rmdir_if_empty_cpp(std::string dir_path) {
#ifdef _WIN32
    return RemoveDirectoryA(dir_path.c_str()) != 0;
#else
    return rmdir(dir_path.c_str()) == 0;
#endif
}
