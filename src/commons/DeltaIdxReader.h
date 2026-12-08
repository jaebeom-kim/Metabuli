#ifndef METABULI_DELTAIDXREADER_H
#define METABULI_DELTAIDXREADER_H

#include <cstdint>
#include <cstddef>
#include <vector>
#include <string>
#include <iostream>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <chrono>
#include <algorithm>
#include <unistd.h>
#include <fcntl.h>

#include "Kmer.h"
#include "common.h"
#include "InfoIndex.h"

#define MEM_SIZE_16MB ((size_t) (16 * 1024 * 1024))
#define MEM_SIZE_32MB ((size_t) (32 * 1024 * 1024))

// --- Branchless LEB128 delta decoding (assumes little-endian) ---------------
// Format 1 stores a delta as big-fragment-first 7-bit groups whose LAST byte
// carries an end flag in its top bit. The naive byte-by-byte loop pays a
// data-dependent branch plus a serial shift-or per fragment; with 1-5
// fragments per delta those branches mispredict often. This decoder instead
// loads 8 bytes once, locates the end flag with ctz, and compacts the
// fragments with SWAR merges — measured 1.4-1.6x the loop decoder across
// realistic delta mixes.
//
// The 15-bit format 0 decoder deliberately stays a plain loop: its deltas are
// mostly 1-2 fragments, the loop branch predicts well, and speculative
// execution across iterations beats any branchless rewrite (measured: SWAR
// and batched-window variants were 0.3-1.1x, a net loss).
//
// Safety: callers refill their buffer whenever fewer than one max-size delta
// remains, so mid-stream the 8-byte load stays within valid data. Near EOF it
// may read stale bytes past `end` but still inside the allocation; they never
// affect the result because ctz picks the FIRST end flag, which belongs to
// the current (valid) delta.
static inline uint64_t decodeDelta7(uint8_t *&p) {
    uint64_t x;
    std::memcpy(&x, p, 8);
    const uint64_t endFlags = x & 0x8080808080808080ULL;
    // bswap reverses the byte-granular fragments outright; the SWAR merges
    // compact the eight 7-bit payloads into 56 bits, big fragment on top.
    uint64_t z = __builtin_bswap64(x) & 0x7F7F7F7F7F7F7F7FULL;
    z = (z & 0x007F007F007F007FULL) | ((z & 0x7F007F007F007F00ULL) >> 1);
    z = (z & 0x00003FFF00003FFFULL) | ((z & 0x3FFF00003FFF0000ULL) >> 2);
    z = (z & 0x000000000FFFFFFFULL) | ((z & 0x0FFFFFFF00000000ULL) >> 4);
    if (unlikely(endFlags == 0)) {
        // >56-bit delta: eight continuation fragments plus one or two more bytes.
        uint8_t *q = p + 8;
        uint8_t byte;
        do {
            byte = *q++;
            z = (z << 7) | (byte & 0x7F);
        } while ((byte & 0x80) == 0);
        p = q;
        return z;
    }
    const unsigned len = (__builtin_ctzll(endFlags) >> 3) + 1; // fragment count, 1..8
    p += len;
    return z >> (7u * (8u - len));
}

class KmerDbReader {
private:
    std::string fileName;

    size_t valueBufferSize;
    uint64_t * valueBuffer;
    size_t valueBufferIdx = 0;
    size_t valueCnt;
    uint64_t lastValue;

    ReadBuffer<uint16_t> deltaIdxBuffer;
    bool fileCompleted = false;
    bool valueBufferCompleted = false;

    void fillValueBuffer() {
        for (; valueCnt < valueBufferSize; ++valueCnt) {
            valueBuffer[valueCnt] = getNextMetamer();
            if (unlikely(valueBuffer[valueCnt] == UINT64_MAX)) {
                fileCompleted = true;
                break;
            }
        }
    }

    uint64_t getNextMetamer() {
        if (deltaIdxBuffer.end < deltaIdxBuffer.p + 7) {
            size_t readCnt = deltaIdxBuffer.loadBuffer(deltaIdxBuffer.end - deltaIdxBuffer.p);
            if (readCnt == 0) {
                return UINT64_MAX; // No more values
            }
        }
        uint64_t diffIn64bit = 0;
        while ((*deltaIdxBuffer.p & 0x8000) == 0) {
            diffIn64bit = (diffIn64bit << 15) | *deltaIdxBuffer.p;
            ++deltaIdxBuffer.p;
        }
        diffIn64bit = (diffIn64bit << 15) | (*deltaIdxBuffer.p & 0x7FFF);
        ++deltaIdxBuffer.p;
        this->lastValue = diffIn64bit + this->lastValue;
        return this->lastValue;
    }

public:
    KmerDbReader(
        std::string fileName,
        size_t valueBufferSize = 32768, 
        size_t readBufferSize = 8192)
        : fileName(fileName),
        valueBufferSize(valueBufferSize), 
        deltaIdxBuffer(fileName, readBufferSize)
    {
        lastValue = 0;
        valueCnt = 0;
        valueBuffer = new uint64_t[valueBufferSize];
        fillValueBuffer();
    }

    ~KmerDbReader() {
        delete[] valueBuffer;
    }

    uint64_t getLastValue() const {
        return lastValue;
    }

    bool isCompleted() const {
        return fileCompleted && valueBufferCompleted;
    }

    uint64_t next() {
        if (unlikely(valueBufferIdx >= valueCnt)) {
            valueCnt = 0;
            valueBufferIdx = 0;
            fillValueBuffer();
        }
        if (unlikely(valueCnt == 0)) {
            valueBufferCompleted = true;
            return uint64_t(); // Return an empty k-mer
        }
        return valueBuffer[valueBufferIdx++];
    }

    void setReadPosition(DiffIdxSplit offset) {
        deltaIdxBuffer.loadBufferAt(offset.diffIdxOffset);
        if (offset.ADkmer == 0 && offset.diffIdxOffset == 0 && offset.infoIdxOffset == 0) {
            valueCnt = 0;
            lastValue = 0;
        } else {
            lastValue = offset.ADkmer;
            valueBuffer[0] = lastValue;
            valueCnt = 1;
        }
        valueBufferIdx = 0;
        fillValueBuffer();
    }

    uint64_t * getValueBuffer() {
        return valueBuffer;
    }

    size_t getValueCnt() const {
        return valueCnt;
    }

};
class DeltaIdxReader {
private:
    std::string deltaIdxFileName;
    std::string infoFileName;
    std::string posFileName;
    size_t totalValueNum;
    bool hasPos = false;

    // To manage values. Non-lazy mode decodes into 16-byte Kmers (value + tax
    // ID). Lazy mode never stores IDs in this buffer (fetchInfos() supplies
    // them per candidate group), so it uses a bare uint64 array instead: half
    // the stride, half the L2 footprint, and no dead id stores.
    size_t valueBufferSize;
    Kmer * valueBuffer = nullptr;          // non-lazy mode
    uint64_t * lazyValueBuffer = nullptr;  // lazy mode
    size_t valueBufferIdx = 0;
    size_t valueCnt;
    uint64_t lastValue;
    
    // To manage delta indices
    ReadBuffer<uint16_t> deltaIdxBuffer;
    // diffIdx encoding: 0 = 15-bit fragment varint (as freshly written by a
    // build); 2 = dedup: LEB128 deltas of DISTINCT values only, plus a sibling
    // dupBits bitmap with one bit per entry (1 = same value as the previous
    // entry) -- what reformat-db produces and builds re-encode to. Format 1
    // (plain LEB128 without dedup) was an interim format and is rejected at
    // load. For format 2 the delta stream is byte-granular, so a separate
    // byte buffer is used and DiffIdxSplit::diffIdxOffset is a byte offset
    // (not a uint16 count); infoIdxOffset stays an entry ordinal, which is
    // also the bit position where the bitmap resumes.
    uint8_t diffIdxFormat = 0;
    std::unique_ptr<ReadBuffer<uint8_t>> deltaByteBuffer;
    // Format 2 bitmap state: current word/lane and entries consumed (the
    // entry cap doubles as EOF detection; bitmap padding bits are never read).
    std::unique_ptr<ReadBuffer<uint64_t>> dupBitsBuffer;
    uint64_t dupWord = 0;
    uint8_t dupLane = 64;
    size_t dedupEntriesRead = 0;
    InfoIndexMetadata infoMetadata;
    bool infoIsPacked = false;
    // Only one info buffer is active. Plain DBs keep the old direct TaxID
    // pointer path; packed DBs decode from uint64 words.
    std::unique_ptr<ReadBuffer<TaxID>> plainInfoBuffer;
    std::unique_ptr<ReadBuffer<uint64_t>> packedInfoBuffer;
    uint8_t packedIdBits = 32;
    uint8_t packedValuesPerWord = 1;
    uint64_t packedIdMask = UINT32_MAX;
    uint64_t packedCurrentWord = 0;
    uint8_t packedLane = 0;
    size_t packedReadCount = 0;
    // Optional per-k-mer positions, read in lockstep with the info index
    // (whether that index is plain or packed). Populated only via the
    // posFileName constructor.
    ReadBuffer<uint16_t> posBuffer;
    bool fileCompleted = false;
    bool valueBufferCompleted = false;

    // --- Lazy info mode (classify-time matchKmers) --------------------------
    // The metamer stream must be decoded fully (deltas are sequential), but
    // tax IDs are only needed for AA-matched candidate groups, which are
    // contiguous ordinal ranges of the sorted k-mer list. In lazy mode next()
    // skips the info stream entirely; fetchInfos() reads a requested range
    // through a small seekable window, so info bytes of never-matched regions
    // are never read from disk.
    bool lazyInfo = false;
    size_t decodeOrdinal = 0;      // ordinal of the next metamer to decode
    size_t bufferBaseOrdinal = 0;  // ordinal of valueBuffer[0]
    std::unique_ptr<ReadBuffer<TaxID>> fetchPlainBuffer;
    std::unique_ptr<ReadBuffer<uint64_t>> fetchWordBuffer;
    size_t fetchCursorOrdinal = SIZE_MAX; // ordinal after the last fetched ID
    uint64_t fetchWord = 0;
    uint8_t fetchLane = 0;
    size_t fetchBufStartElem = SIZE_MAX;  // file element index of the window start
    static constexpr size_t FETCH_SEEK_READ = 512; // elements per cold seek (4 KB)
    // Lazy-mode position fetching: positions are fixed-width uint16, 1:1 with
    // info ordinals, so posBuffer doubles as the seekable fetch window
    // (nextPos() never runs in lazy mode). Cursor state mirrors fetchInfos'.
    static constexpr size_t FETCH_WINDOW_POS = 131072; // 256 KB of uint16
    size_t fetchPosCursorOrdinal = SIZE_MAX; // ordinal after the last fetched pos
    size_t fetchPosBufStartElem = SIZE_MAX;  // file element index of the window start

    void fillValueBufferLazy() {
        CpuPhaseTimer timer(&tlsDecodeNanos);
        if (valueCnt == 0) {
            bufferBaseOrdinal = decodeOrdinal;
        }
        if (diffIdxFormat == 2) {
            fillValueBufferLazyDedup();
        } else {
            for (; valueCnt < valueBufferSize && decodeOrdinal < totalValueNum; ++valueCnt) {
                const uint64_t v = getNextMetamer();
                if (unlikely(v == UINT64_MAX)) {
                    fileCompleted = true;
                    break;
                }
                lazyValueBuffer[valueCnt] = v; // ids come from fetchInfos()
                ++decodeOrdinal;
            }
        }
        if (decodeOrdinal >= totalValueNum) {
            fileCompleted = true;
        }
    }

    // Batched lazy decode for the dedup format. The bitmap is walked one word
    // (<= 64 entries) at a time: the window's 0-bit count says exactly how many
    // distinct deltas it needs, those are decoded with the batched 8-byte LEB
    // window (one load + ctz amortized over ~4 deltas at ~2 B/delta; per delta
    // only register shifts remain), then the entries are emitted in order,
    // 1-bits repeating the previous value. Values are capped by the buffer and
    // totalValueNum, so stale bytes past EOF (readable allocation slack) can
    // never emit a value.
    void fillValueBufferLazyDedup() {
        ReadBuffer<uint8_t> & rb = *deltaByteBuffer;
        uint8_t * p = rb.p;
        const uint8_t * end = rb.end;
        size_t cnt = valueCnt;
        uint64_t last = lastValue;
        size_t ord = decodeOrdinal;
        uint64_t scratch[64];

        while (cnt < valueBufferSize && ord < totalValueNum) {
            if (unlikely(dupLane == 64)) {
                if (unlikely(dupBitsBuffer->p >= dupBitsBuffer->end)) {
                    if (dupBitsBuffer->loadBuffer() == 0) {
                        fileCompleted = true;
                        break;
                    }
                }
                dupWord = *dupBitsBuffer->p++;
                dupLane = 0;
            }
            const size_t L = std::min<size_t>(
                {static_cast<size_t>(64 - dupLane), valueBufferSize - cnt, totalValueNum - ord});
            const uint64_t bits = (dupWord >> dupLane)
                & (L == 64 ? ~0ULL : ((1ULL << L) - 1));
            const size_t zeros = L - static_cast<size_t>(__builtin_popcountll(bits));

            // Decode this window's distinct deltas (batched).
            uint64_t runner = last;
            size_t d = 0;
            bool truncated = false;
            while (d < zeros) {
                if (unlikely(end - p < 10)) { // keep one max-size delta loadable
                    rb.p = p;
                    if (rb.loadBuffer(end - p) == 0) {
                        truncated = true;
                        break;
                    }
                    p = rb.p;
                    end = rb.end;
                }
                uint64_t x;
                std::memcpy(&x, p, 8);
                const uint64_t endFlags = x & 0x8080808080808080ULL;
                if (unlikely(endFlags == 0)) { // >56-bit delta: per-delta fallback
                    runner += decodeDelta7(p);
                    scratch[d++] = runner;
                    continue;
                }
                // Compact the eight 7-bit payloads once per window (big
                // fragment on top), then slice each delta out with shifts.
                uint64_t z = __builtin_bswap64(x) & 0x7F7F7F7F7F7F7F7FULL;
                z = (z & 0x007F007F007F007FULL) | ((z & 0x7F007F007F007F00ULL) >> 1);
                z = (z & 0x00003FFF00003FFFULL) | ((z & 0x3FFF00003FFF0000ULL) >> 2);
                z = (z & 0x000000000FFFFFFFULL) | ((z & 0x0FFFFFFF00000000ULL) >> 4);
                uint64_t flags = endFlags;
                unsigned prev = 0;
                do {
                    const unsigned idx = (unsigned)(__builtin_ctzll(flags) >> 3);
                    const unsigned nf = idx - prev + 1;
                    runner += (z >> (7u * (7u - idx))) & ((1ULL << (7u * nf)) - 1);
                    scratch[d++] = runner;
                    flags &= flags - 1;
                    prev = idx + 1;
                } while (flags != 0 && d < zeros);
                p += prev; // only consumed deltas; the rest re-decode next fill
            }
            if (unlikely(truncated)) { // short file; emit nothing half-done
                fileCompleted = true;
                break;
            }

            // Emit the window's entries in order (1-bit = repeat previous).
            d = 0;
            for (size_t i = 0; i < L; ++i) {
                if (!((bits >> i) & 1)) {
                    last = scratch[d++];
                }
                lazyValueBuffer[cnt++] = last;
            }
            dupLane += static_cast<uint8_t>(L);
            ord += L;
        }
        rb.p = p;
        valueCnt = cnt;
        lastValue = last;
        decodeOrdinal = ord;
        dedupEntriesRead = ord; // keep the per-value (eager) cursor in sync
    }

    // Reads one position in lockstep with the info stream, refilling as needed.
    // Positions are 1:1 with info IDs regardless of whether the info is packed.
    inline uint16_t nextPos() {
        if (unlikely(posBuffer.p == posBuffer.end)) {
            posBuffer.loadBuffer();
        }
        return *posBuffer.p++;
    }

    void fillValueBuffer() {
        if (lazyInfo) {
            fillValueBufferLazy();
            return;
        }
        // Format is chosen once per refill, not once per ID. This keeps legacy
        // uint32 databases on the same hot path they used before bitpacking.
        if (unlikely(infoIsPacked)) {
            switch (packedIdBits) {
                case 8:  fillValueBufferPacked<8>(); break;
                case 10: fillValueBufferPacked<10>(); break;
                case 12: fillValueBufferPacked<12>(); break;
                case 16: fillValueBufferPacked<16>(); break;
                case 21: fillValueBufferPacked<21>(); break;
                default: fillValueBufferPackedGeneric(); break;
            }
            return;
        }
        fillValueBufferPlain();
    }

    void fillValueBufferPlain() {
        for (; valueCnt < valueBufferSize; ++valueCnt) {
            if (unlikely(plainInfoBuffer->p == plainInfoBuffer->end)) {
                if (hasPos && posBuffer.p != posBuffer.end) {
                    std::cerr << "Error: Info buffer is exhausted but position buffer is not. This should not happen." << std::endl;
                    exit(EXIT_FAILURE);
                }
                size_t readCnt = plainInfoBuffer->loadBuffer();
                if (readCnt == 0) {
                    fileCompleted = true;
                    break;
                }
            }

            valueBuffer[valueCnt].tInfo.taxId = *plainInfoBuffer->p++;
            valueBuffer[valueCnt].value = getNextMetamer();

            if (hasPos) {
                valueBuffer[valueCnt].tInfo.pos = nextPos();
            }
        }
    }

    template <uint8_t ID_BITS>
    void fillValueBufferPacked() {
        static constexpr uint8_t VALUES_PER_WORD = InfoIndex::WORD_BITS / ID_BITS;
        static constexpr uint64_t ID_MASK = (uint64_t{1} << ID_BITS) - 1;

        while (valueCnt < valueBufferSize && packedReadCount < totalValueNum) {
            if (unlikely(packedLane >= VALUES_PER_WORD)) {
                if (unlikely(!loadPackedWord())) {
                    break;
                }
            }

            // Decode all remaining lanes from the current word before touching
            // the packed input buffer again. ID_BITS is a compile-time constant
            // in the common formats, so shifts and masks optimize well.
            while (valueCnt < valueBufferSize &&
                   packedLane < VALUES_PER_WORD &&
                   packedReadCount < totalValueNum) {
                valueBuffer[valueCnt].tInfo.taxId =
                    static_cast<TaxID>((packedCurrentWord >> (packedLane * ID_BITS)) & ID_MASK);
                valueBuffer[valueCnt].value = getNextMetamer();
                if (hasPos) {
                    valueBuffer[valueCnt].tInfo.pos = nextPos();
                }
                ++valueCnt;
                ++packedLane;
                ++packedReadCount;
            }
        }
        if (unlikely(packedReadCount >= totalValueNum)) {
            fileCompleted = true;
        }
    }

    void fillValueBufferPackedGeneric() {
        while (valueCnt < valueBufferSize && packedReadCount < totalValueNum) {
            if (unlikely(packedLane >= packedValuesPerWord)) {
                if (unlikely(!loadPackedWord())) {
                    break;
                }
            }
            while (valueCnt < valueBufferSize &&
                   packedLane < packedValuesPerWord &&
                   packedReadCount < totalValueNum) {
                valueBuffer[valueCnt].tInfo.taxId =
                    static_cast<TaxID>((packedCurrentWord >> (packedLane * packedIdBits)) & packedIdMask);
                valueBuffer[valueCnt].value = getNextMetamer();
                if (hasPos) {
                    valueBuffer[valueCnt].tInfo.pos = nextPos();
                }
                ++valueCnt;
                ++packedLane;
                ++packedReadCount;
            }
        }
        if (unlikely(packedReadCount >= totalValueNum)) {
            fileCompleted = true;
        }
    }

    inline bool loadPackedWord() {
        if (unlikely(packedInfoBuffer->p >= packedInfoBuffer->end)) {
            if (packedInfoBuffer->loadBuffer() == 0) {
                fileCompleted = true;
                return false;
            }
        }
        packedCurrentWord = *packedInfoBuffer->p++;
        packedLane = 0;
        return true;
    }

    void loadPackedInfoAt(size_t logicalOffset) {
        packedReadCount = logicalOffset;
        const size_t wordOffset = logicalOffset / packedValuesPerWord;
        const uint8_t targetLane = logicalOffset % packedValuesPerWord;
        packedInfoBuffer->loadBufferAt(wordOffset);

        // Starting exactly on a word boundary lets the normal refill path load
        // the word. Starting inside a word needs that word cached immediately.
        packedCurrentWord = 0;
        packedLane = packedValuesPerWord;
        if (targetLane != 0) {
            loadPackedWord();
            packedLane = targetLane;
        }
    }

    inline bool readNextPackedIdGeneric(uint32_t &taxId) {
        if (unlikely(packedReadCount >= totalValueNum)) {
            return false;
        }
        if (unlikely(packedLane >= packedValuesPerWord && !loadPackedWord())) {
            return false;
        }
        taxId = static_cast<uint32_t>((packedCurrentWord >> (packedLane * packedIdBits)) & packedIdMask);
        ++packedLane;
        ++packedReadCount;
        return true;
    }

    template <uint8_t ID_BITS>
    inline bool readNextPackedId(uint32_t &taxId) {
        static constexpr uint8_t VALUES_PER_WORD = InfoIndex::WORD_BITS / ID_BITS;
        static constexpr uint64_t ID_MASK = (uint64_t{1} << ID_BITS) - 1;
        if (unlikely(packedReadCount >= totalValueNum)) {
            return false;
        }
        if (unlikely(packedLane >= VALUES_PER_WORD && !loadPackedWord())) {
            return false;
        }
        taxId = static_cast<uint32_t>((packedCurrentWord >> (packedLane * ID_BITS)) & ID_MASK);
        ++packedLane;
        ++packedReadCount;
        return true;
    }

    bool readNextPackedId(uint32_t &taxId) {
        // This is used only after a split seek to seed valueBuffer[0]. Bulk
        // streaming uses fillValueBufferPacked() above.
        switch (packedIdBits) {
            case 8:  return readNextPackedId<8>(taxId);
            case 10: return readNextPackedId<10>(taxId);
            case 12: return readNextPackedId<12>(taxId);
            case 16: return readNextPackedId<16>(taxId);
            case 21: return readNextPackedId<21>(taxId);
            default: return readNextPackedIdGeneric(taxId);
        }
    }

    // Format 2: one bitmap bit per entry decides whether to repeat the
    // previous value (bit 1) or decode the next distinct delta (bit 0), so
    // every consumer sees the same per-entry value stream as formats 0/1.
    uint64_t getNextMetamerDedup() {
        if (unlikely(dedupEntriesRead >= totalValueNum)) {
            return UINT64_MAX;
        }
        if (unlikely(dupLane == 64)) {
            if (unlikely(dupBitsBuffer->p >= dupBitsBuffer->end)) {
                if (dupBitsBuffer->loadBuffer() == 0) {
                    return UINT64_MAX;
                }
            }
            dupWord = *dupBitsBuffer->p++;
            dupLane = 0;
        }
        const bool dup = (dupWord >> dupLane) & 1;
        ++dupLane;
        ++dedupEntriesRead;
        if (!dup) {
            if (unlikely(deltaByteBuffer->end - deltaByteBuffer->p < 10)) {
                size_t readCnt = deltaByteBuffer->loadBuffer(deltaByteBuffer->end - deltaByteBuffer->p);
                if (readCnt == 0) {
                    return UINT64_MAX;
                }
            }
            lastValue += decodeDelta7(deltaByteBuffer->p);
        }
        return lastValue;
    }

    uint64_t getNextMetamer() {
        if (unlikely(diffIdxFormat == 2)) {
            return getNextMetamerDedup();
        }
        if (unlikely(deltaIdxBuffer.end - deltaIdxBuffer.p < 5)) {
            size_t readCnt = deltaIdxBuffer.loadBuffer(deltaIdxBuffer.end - deltaIdxBuffer.p);
            if (readCnt == 0) {
                return UINT64_MAX; // No more values
            }
        }

        uint16_t* p = deltaIdxBuffer.p;
        uint64_t diffIn64bit = 0;
        uint16_t word;

        do {
            word = *p++;
            diffIn64bit = (diffIn64bit << 15) | (word & 0x7FFF);
        } while ((word & 0x8000) == 0);

        deltaIdxBuffer.p = p;
        lastValue += diffIn64bit;
        return lastValue;
    }

public:
    // Format 2 keeps its same-value bitmap next to the diffIdx file.
    static std::string dupBitsFileName(const std::string & diffIdxFileName) {
        const size_t slash = diffIdxFileName.find_last_of('/');
        return (slash == std::string::npos)
            ? "dupBits" : diffIdxFileName.substr(0, slash + 1) + "dupBits";
    }

    // Reads Diffidx_format from the sibling db.parameters of a diffIdx file.
    static uint8_t loadDiffidxFormat(const std::string & diffIdxFileName) {
        const size_t slash = diffIdxFileName.find_last_of('/');
        const std::string paramFile = (slash == std::string::npos)
            ? "db.parameters" : diffIdxFileName.substr(0, slash + 1) + "db.parameters";
        std::ifstream in(paramFile);
        if (!in.is_open()) {
            return 0;
        }
        std::string line;
        uint8_t fmt = 0;
        while (std::getline(in, line)) {
            const size_t tab = line.find('\t');
            if (tab == std::string::npos) continue;
            if (line.compare(0, tab, "Diffidx_format") == 0) {
                fmt = static_cast<uint8_t>(std::stoul(line.substr(tab + 1)));
            }
        }
        return fmt;
    }

    // deferInitialFill: skip the constructor's decode of the first buffer from
    // file offset 0. Callers that always setReadPosition() before reading
    // (classify-time matchKmers*) would otherwise pay a wasted read + decode.
    // prefetch: mark the stream buffers eligible for double-buffered
    // read-ahead (active only with METABULI_PREFETCH=1; see common.h).
    DeltaIdxReader(
        std::string deltaIdxFileName,
        std::string infoFileName,
        size_t valueBufferSize = 32768,
        size_t readBufferSize = 8192,
        bool lazyInfo = false,
        bool deferInitialFill = false,
        bool prefetch = false)
        : deltaIdxFileName(deltaIdxFileName),
        infoFileName(infoFileName),
        valueBufferSize(valueBufferSize),
        deltaIdxBuffer(deltaIdxFileName, readBufferSize, prefetch),
        infoMetadata(InfoIndex::loadMetadata(infoFileName)),
        lazyInfo(lazyInfo)
    {
        lastValue = 0;
        valueCnt = 0;
        if (lazyInfo) {
            lazyValueBuffer = new uint64_t[valueBufferSize];
        } else {
            valueBuffer = new Kmer[valueBufferSize];
        }
        diffIdxFormat = loadDiffidxFormat(deltaIdxFileName);
        if (diffIdxFormat == 1) {
            std::cerr << "Error: " << deltaIdxFileName << " uses diffIdx format 1 "
                         "(plain LEB128), which is no longer supported.\n"
                         "       Re-encode the format 0 source with reformat-db (format 2)."
                      << std::endl;
            exit(EXIT_FAILURE);
        }
        if (diffIdxFormat == 2) {
            // readBufferSize is a uint16 count historically; keep the same byte
            // budget for the byte-granular LEB128 stream.
            deltaByteBuffer = std::make_unique<ReadBuffer<uint8_t>>(deltaIdxFileName,
                                                                    readBufferSize * 2,
                                                                    prefetch);
            dupBitsBuffer = std::make_unique<ReadBuffer<uint64_t>>(
                dupBitsFileName(deltaIdxFileName), readBufferSize / 4, prefetch);
        }
        infoIsPacked = infoMetadata.isPacked();
        // The on-demand fetch window is deliberately small: a seek costs one
        // window read, so dense regions stream as before while sparse regions
        // skip whole stretches of the info file.
        constexpr size_t FETCH_WINDOW_WORDS = 32768;  // 256 KB
        constexpr size_t FETCH_WINDOW_IDS = 65536;    // 256 KB
        if (infoIsPacked) {
            packedIdBits = infoMetadata.idBits;
            packedValuesPerWord = InfoIndex::idsPerWord(packedIdBits);
            packedIdMask = InfoIndex::maskForBits(packedIdBits);
            totalValueNum = infoMetadata.idCount;
            if (lazyInfo) {
                fetchWordBuffer = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                         FETCH_WINDOW_WORDS,
                                                                         prefetch);
            } else {
                // readBufferSize is historically a count of 32-bit IDs. A half-size
                // uint64 buffer keeps roughly the same byte budget for packed data.
                const size_t wordBufferSize = std::max<size_t>(1, readBufferSize / 2);
                packedInfoBuffer = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                          wordBufferSize,
                                                                          prefetch);
                packedLane = packedValuesPerWord;
            }
        } else {
            totalValueNum = FileUtil::getFileSize(infoFileName) / sizeof(TaxID);
            if (lazyInfo) {
                fetchPlainBuffer = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      FETCH_WINDOW_IDS,
                                                                      prefetch);
            } else {
                plainInfoBuffer = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      readBufferSize,
                                                                      prefetch);
            }
        }
        if (!deferInitialFill) {
            fillValueBuffer();
        }
    }

    // Position-index variant: an info index plus a separate per-k-mer position
    // file, both 1:1 with the k-mer list. In lazy mode BOTH side streams are
    // deferred to fetchInfos()/fetchPoss(), so info/pos regions that never
    // match a query are never read.
    DeltaIdxReader(
        std::string deltaIdxFileName,
        std::string infoFileName,
        std::string posFileName,
        size_t valueBufferSize = 32768,
        size_t readBufferSize = 8192,
        bool lazyInfo = false,
        bool deferInitialFill = false,
        bool prefetch = false)
        : deltaIdxFileName(deltaIdxFileName),
        infoFileName(infoFileName),
        posFileName(posFileName),
        valueBufferSize(valueBufferSize),
        deltaIdxBuffer(deltaIdxFileName, readBufferSize, prefetch),
        infoMetadata(InfoIndex::loadMetadata(infoFileName)),
        posBuffer(posFileName, lazyInfo ? FETCH_WINDOW_POS : readBufferSize, prefetch),
        lazyInfo(lazyInfo)
    {
        lastValue = 0;
        valueCnt = 0;
        if (lazyInfo) {
            lazyValueBuffer = new uint64_t[valueBufferSize];
        } else {
            valueBuffer = new Kmer[valueBufferSize];
        }
        hasPos = true;
        diffIdxFormat = loadDiffidxFormat(deltaIdxFileName);
        if (diffIdxFormat == 1) {
            std::cerr << "Error: " << deltaIdxFileName << " uses diffIdx format 1 "
                         "(plain LEB128), which is no longer supported.\n"
                         "       Re-encode the format 0 source with reformat-db (format 2)."
                      << std::endl;
            exit(EXIT_FAILURE);
        }
        if (diffIdxFormat == 2) {
            deltaByteBuffer = std::make_unique<ReadBuffer<uint8_t>>(deltaIdxFileName,
                                                                    readBufferSize * 2,
                                                                    prefetch);
            dupBitsBuffer = std::make_unique<ReadBuffer<uint64_t>>(
                dupBitsFileName(deltaIdxFileName), readBufferSize / 4, prefetch);
        }
        // Position DBs pack their info index like any other DB; positions live
        // in a separate file read in lockstep with the (plain or packed) IDs.
        infoIsPacked = infoMetadata.isPacked();
        constexpr size_t FETCH_WINDOW_WORDS = 32768;  // 256 KB
        constexpr size_t FETCH_WINDOW_IDS = 65536;    // 256 KB
        if (infoIsPacked) {
            packedIdBits = infoMetadata.idBits;
            packedValuesPerWord = InfoIndex::idsPerWord(packedIdBits);
            packedIdMask = InfoIndex::maskForBits(packedIdBits);
            totalValueNum = infoMetadata.idCount;
            if (lazyInfo) {
                fetchWordBuffer = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                         FETCH_WINDOW_WORDS,
                                                                         prefetch);
            } else {
                const size_t wordBufferSize = std::max<size_t>(1, readBufferSize / 2);
                packedInfoBuffer = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                          wordBufferSize,
                                                                          prefetch);
                packedLane = packedValuesPerWord;
            }
        } else {
            totalValueNum = FileUtil::getFileSize(infoFileName) / sizeof(TaxID);
            if (lazyInfo) {
                fetchPlainBuffer = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      FETCH_WINDOW_IDS,
                                                                      prefetch);
            } else {
                plainInfoBuffer = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      readBufferSize,
                                                                      prefetch);
            }
        }
        if (!deferInitialFill) {
            fillValueBuffer();
        }
    }

    ~DeltaIdxReader() {
        delete[] valueBuffer;
        delete[] lazyValueBuffer;
    }

    // void setPosBuffer(const std::string & posFileName) {
    //     this->posFileName = posFileName;
    //     posBuffer = ReadBuffer<uint16_t>(posFileName, readBufferSize);
    //     hasPos = true;
    // }


    uint64_t getLastValue() const {
        return lastValue;
    }

    // Copy values <= maxValue to the provided buffer
    size_t getValues(Kmer * largeBuffer, uint64_t maxValue) {
        size_t n = 0;
        while (n < valueCnt && valueBuffer[n].value <= maxValue) {
            ++n;
        }
        if (n > 0) {
            std::memcpy(largeBuffer, valueBuffer, n * sizeof(Kmer));
            std::memmove(valueBuffer, valueBuffer + n, (valueCnt - n) * sizeof(Kmer));
            valueCnt -= n;
            if (!fileCompleted) fillValueBuffer();
            if (valueCnt == 0) {
                valueBufferCompleted = true;
            }
        }
        return n;
    }

    bool isCompleted() const {
        return fileCompleted && valueBufferCompleted;
    }

    size_t getTotalValueNum() const {
        return totalValueNum;
    }

    Kmer next() {
        if (unlikely(valueBufferIdx >= valueCnt)) {
            valueCnt = 0;
            valueBufferIdx = 0;
            fillValueBuffer();
        }
        if (unlikely(valueCnt == 0)) {
            valueBufferCompleted = true;
            return Kmer(); // Return an empty k-mer
        }
        return valueBuffer[valueBufferIdx++];
    }

    // --- Lazy-mode window API ------------------------------------------------
    // Instead of handing out one value per call, the reader lends the whole
    // decoded window [begin, end) of bare metamer values for pointer-based
    // scanning. The consumer walks its own cursor and asks for the next
    // window only when the current one is fully consumed; per-value bounds
    // checks and call overhead disappear from the join loop.

    // Window as left by the constructor or setReadPosition() (nothing consumed).
    void currentWindow(const uint64_t *&begin, const uint64_t *&end) const {
        begin = lazyValueBuffer + valueBufferIdx;
        end = lazyValueBuffer + valueCnt;
    }

    // The current window is fully consumed: decode the next one. Returns
    // false (empty window) at the end of the stream. Invalidates pointers
    // into the previous window.
    bool nextWindow(const uint64_t *&begin, const uint64_t *&end) {
        valueCnt = 0;
        valueBufferIdx = 0;
        fillValueBuffer();
        if (unlikely(valueCnt == 0)) {
            valueBufferCompleted = true;
            begin = lazyValueBuffer;
            end = lazyValueBuffer;
            return false;
        }
        begin = lazyValueBuffer;
        end = lazyValueBuffer + valueCnt;
        return true;
    }

    // Ordinal (position in the full sorted k-mer list) of the value *p points
    // at; valid only for pointers into the current window.
    size_t ordinalOf(const uint64_t *p) const {
        return bufferBaseOrdinal + static_cast<size_t>(p - lazyValueBuffer);
    }

    Kmer current() {
        if (unlikely(valueBufferIdx >= valueCnt)) {
            valueCnt = 0;
            valueBufferIdx = 0;
            fillValueBuffer();
        }
        if (unlikely(valueCnt == 0)) {
            valueBufferCompleted = true;
            return {UINT64_MAX, UINT32_MAX}; // Return a dummy k-mer
        }
        return valueBuffer[valueBufferIdx];
    }

    void setReadPosition(DiffIdxSplit offset) {
        // The same reader instance can be reused for multiple query splits.
        // Seeking must clear EOF state from any previous scan.
        fileCompleted = false;
        valueBufferCompleted = false;
        if (diffIdxFormat == 2) {
            // Format 2 split offsets are byte positions into the LEB128 stream.
            deltaByteBuffer->loadBufferAt(offset.diffIdxOffset);
        } else {
            deltaIdxBuffer.loadBufferAt(offset.diffIdxOffset);
        }
        if (diffIdxFormat == 2) {
            // The bitmap resumes at the entry AFTER the anchor k-mer: its
            // remaining duplicates carry bit 1 and re-emit ADkmer.
            const size_t bitPos = offset.infoIdxOffset;
            dupBitsBuffer->loadBufferAt(bitPos / 64);
            if (bitPos % 64 != 0 && dupBitsBuffer->p < dupBitsBuffer->end) {
                dupWord = *dupBitsBuffer->p++;
                dupLane = (uint8_t)(bitPos % 64);
            } else {
                dupLane = 64; // next read loads a fresh word
            }
            dedupEntriesRead = bitPos;
        }
        const size_t infoOffset = offset.infoIdxOffset - (offset.ADkmer != 0);
        if (lazyInfo) {
            // Only ordinal bookkeeping; the info file is touched by
            // fetchInfos() alone.
            if (offset.ADkmer == 0 && offset.diffIdxOffset == 0 && offset.infoIdxOffset == 0) {
                valueCnt = 0;
                lastValue = 0;
                decodeOrdinal = 0;
                bufferBaseOrdinal = 0;
            } else {
                lastValue = offset.ADkmer;
                lazyValueBuffer[0] = lastValue;
                valueCnt = 1;
                bufferBaseOrdinal = infoOffset;  // the anchor k-mer's ordinal
                decodeOrdinal = infoOffset + 1;
            }
            valueBufferIdx = 0;
            fillValueBuffer();
            return;
        }
        if (infoIsPacked) {
            // Split offsets are logical ID counts. Packed files translate that
            // once at seek time, then stream IDs from the chosen word/lane.
            loadPackedInfoAt(infoOffset);
        } else {
            plainInfoBuffer->loadBufferAt(infoOffset);
        }
        if (hasPos) {
            // Positions are 1:1 with info entries, so the same logical offset applies.
            posBuffer.loadBufferAt(infoOffset);
        }
        if (offset.ADkmer == 0 && offset.diffIdxOffset == 0 && offset.infoIdxOffset == 0) {
            valueCnt = 0;
            lastValue = 0;
        } else {
            lastValue = offset.ADkmer;
            valueBuffer[0].value = lastValue;
            if (infoIsPacked) {
                uint32_t taxId = 0;
                readNextPackedId(taxId);
                valueBuffer[0].tInfo.taxId = static_cast<TaxID>(taxId);
            } else {
                valueBuffer[0].tInfo.taxId = *plainInfoBuffer->p++;
            }
            if (hasPos) {
                valueBuffer[0].tInfo.pos = *posBuffer.p++;
            }
            valueCnt = 1;
        }
        valueBufferIdx = 0;
        fillValueBuffer();
    }

    // Lazy mode: read n tax IDs starting at startOrdinal. Candidate groups are
    // contiguous and visited in ascending order, so consecutive calls either
    // continue the window (dense regions, streamed as before) or seek forward
    // (sparse regions, skipping unread info bytes).
    void fetchInfos(size_t startOrdinal, size_t n, uint32_t *out) {
        CpuPhaseTimer timer(&tlsFetchNanos);
        if (infoIsPacked) {
            if (startOrdinal != fetchCursorOrdinal) {
                const size_t wordOffset = startOrdinal / packedValuesPerWord;
                const uint8_t targetLane = startOrdinal % packedValuesPerWord;
                const size_t bufWords = fetchWordBuffer->end - fetchWordBuffer->start;
                if (fetchBufStartElem != SIZE_MAX
                    && wordOffset >= fetchBufStartElem
                    && wordOffset < fetchBufStartElem + bufWords) {
                    // Target is already buffered: reposition without a syscall.
                    fetchWordBuffer->p = fetchWordBuffer->start + (wordOffset - fetchBufStartElem);
                } else {
                    // Cold seek: read only a small chunk; a dense region keeps
                    // extending via sequential refills below.
                    const size_t lastWord = (startOrdinal + n - 1) / packedValuesPerWord;
                    const size_t wordsNeeded = lastWord - wordOffset + 1;
                    fetchWordBuffer->loadBufferAt(wordOffset,
                                                  std::max(wordsNeeded, FETCH_SEEK_READ));
                    fetchBufStartElem = wordOffset;
                }
                fetchLane = packedValuesPerWord; // force a word load
                if (targetLane != 0) {
                    fetchWord = *fetchWordBuffer->p++;
                    fetchLane = targetLane;
                }
            }
            for (size_t k = 0; k < n; ++k) {
                if (fetchLane >= packedValuesPerWord) {
                    if (unlikely(fetchWordBuffer->p >= fetchWordBuffer->end)) {
                        fetchBufStartElem += fetchWordBuffer->end - fetchWordBuffer->start;
                        fetchWordBuffer->loadBuffer();
                    }
                    fetchWord = *fetchWordBuffer->p++;
                    fetchLane = 0;
                }
                out[k] = static_cast<uint32_t>(
                    (fetchWord >> (fetchLane * packedIdBits)) & packedIdMask);
                ++fetchLane;
            }
        } else {
            if (startOrdinal != fetchCursorOrdinal) {
                const size_t bufIds = fetchPlainBuffer->end - fetchPlainBuffer->start;
                if (fetchBufStartElem != SIZE_MAX
                    && startOrdinal >= fetchBufStartElem
                    && startOrdinal < fetchBufStartElem + bufIds) {
                    fetchPlainBuffer->p = fetchPlainBuffer->start + (startOrdinal - fetchBufStartElem);
                } else {
                    fetchPlainBuffer->loadBufferAt(startOrdinal, std::max(n, FETCH_SEEK_READ));
                    fetchBufStartElem = startOrdinal;
                }
            }
            for (size_t k = 0; k < n; ++k) {
                if (unlikely(fetchPlainBuffer->p >= fetchPlainBuffer->end)) {
                    fetchBufStartElem += fetchPlainBuffer->end - fetchPlainBuffer->start;
                    fetchPlainBuffer->loadBuffer();
                }
                out[k] = static_cast<uint32_t>(*fetchPlainBuffer->p++);
            }
        }
        fetchCursorOrdinal = startOrdinal + n;
    }

    // Lazy mode: read n positions starting at startOrdinal. Positions are
    // fixed-width uint16, 1:1 with info ordinals, so the same
    // continue-or-seek window logic as fetchInfos' plain path applies;
    // posBuffer doubles as the fetch window (nextPos() never runs in lazy
    // mode).
    void fetchPoss(size_t startOrdinal, size_t n, uint16_t *out) {
        CpuPhaseTimer timer(&tlsFetchNanos);
        if (startOrdinal != fetchPosCursorOrdinal) {
            const size_t bufElems = posBuffer.end - posBuffer.start;
            if (fetchPosBufStartElem != SIZE_MAX
                && startOrdinal >= fetchPosBufStartElem
                && startOrdinal < fetchPosBufStartElem + bufElems) {
                // Target is already buffered: reposition without a syscall.
                posBuffer.p = posBuffer.start + (startOrdinal - fetchPosBufStartElem);
            } else {
                posBuffer.loadBufferAt(startOrdinal, std::max(n, FETCH_SEEK_READ));
                fetchPosBufStartElem = startOrdinal;
            }
        }
        for (size_t k = 0; k < n; ++k) {
            if (unlikely(posBuffer.p >= posBuffer.end)) {
                fetchPosBufStartElem += posBuffer.end - posBuffer.start;
                posBuffer.loadBuffer();
            }
            out[k] = *posBuffer.p++;
        }
        fetchPosCursorOrdinal = startOrdinal + n;
    }

    Kmer  * getValueBuffer() {
        return valueBuffer;
    }

    size_t getValueCnt() const {
        return valueCnt;
    }
};
#endif // METABULI_DELTAIDXREADER_H
