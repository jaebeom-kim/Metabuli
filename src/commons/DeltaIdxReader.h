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
    uint8_t diffIdxFormat = 0;

    // To manage values
    size_t valueBufferSize;
    Kmer * valueBuffer = nullptr;          // non-lazy mode
    uint64_t * lazyValueBuffer = nullptr;  // lazy mode
    size_t valueBufferIdx = 0;
    size_t valueCnt;
    uint64_t lastValue;
    
    // ---- Delta stream, exactly one active by diffIdxFormat ------------------
    // Format 0: 15-bit fragment varint stream.
    struct Format0Stream {
        std::unique_ptr<ReadBuffer<uint16_t>> buf;
    };
    // Format 2: LEB128 deltas of distinct values + dupBits bitmap, with the
    // mid-word bitmap cursor (the entry cap doubles as EOF detection; bitmap
    // padding bits are never read).
    struct DedupStream {
        std::unique_ptr<ReadBuffer<uint8_t>> deltaBytes;
        std::unique_ptr<ReadBuffer<uint64_t>> dupBits;
        uint64_t dupWord = 0;
        uint8_t dupLane = 64;
        size_t entriesRead = 0;
    };
    Format0Stream fmt0;
    DedupStream fmt2;

    // ---- Info index layout (both modes) -------------------------------------
    InfoIndexMetadata infoMetadata;
    bool infoIsPacked = false;
    uint8_t packedIdBits = 32;
    uint8_t packedValuesPerWord = 1;
    uint64_t packedIdMask = UINT32_MAX;

    // ---- Eager info streaming (lockstep with the metamers; !lazyInfo) -------
    // Exactly one buffer active by infoIsPacked; word/lane/readCount are the
    // packed stream's mid-word cursor.
    struct EagerInfo {
        std::unique_ptr<ReadBuffer<TaxID>> plain;
        std::unique_ptr<ReadBuffer<uint64_t>> packed;
        uint64_t word = 0;
        uint8_t lane = 0;
        size_t readCount = 0;
    };
    EagerInfo eagerInfo;

    ReadBuffer<uint16_t> posBuffer;
    bool fileCompleted = false;
    bool valueBufferCompleted = false;

    // ---- Lazy info mode (classify-time matchKmers) --------------------------
    bool lazyInfo = false;
    size_t decodeOrdinal = 0;      // ordinal of the next metamer to decode
    size_t bufferBaseOrdinal = 0;  // ordinal of valueBuffer[0]
    struct LazyFetch {
        std::unique_ptr<ReadBuffer<TaxID>> plain;
        std::unique_ptr<ReadBuffer<uint64_t>> words;
        size_t cursorOrdinal = SIZE_MAX;    // ordinal after the last fetched ID
        uint64_t word = 0;
        uint8_t lane = 0;
        size_t bufStartElem = SIZE_MAX;     // file element index of the window start
        size_t posCursorOrdinal = SIZE_MAX; // ordinal after the last fetched pos
        size_t posBufStartElem = SIZE_MAX;  // pos window start element
    };
    LazyFetch fetch;
    static constexpr size_t FETCH_SEEK_READ = 512; // elements per cold seek (4 KB)
    static constexpr size_t FETCH_WINDOW_POS = 131072; // 256 KB of uint16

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
        ReadBuffer<uint8_t> & rb = *fmt2.deltaBytes;
        uint8_t * p = rb.p;
        const uint8_t * end = rb.end;
        size_t cnt = valueCnt;
        uint64_t last = lastValue;
        size_t ord = decodeOrdinal;
        uint64_t scratch[64];

        while (cnt < valueBufferSize && ord < totalValueNum) {
            if (unlikely(fmt2.dupLane == 64)) {
                if (unlikely(fmt2.dupBits->p >= fmt2.dupBits->end)) {
                    if (fmt2.dupBits->loadBuffer() == 0) {
                        fileCompleted = true;
                        break;
                    }
                }
                fmt2.dupWord = *fmt2.dupBits->p++;
                fmt2.dupLane = 0;
            }
            const size_t L = std::min<size_t>(
                {static_cast<size_t>(64 - fmt2.dupLane), valueBufferSize - cnt, totalValueNum - ord});
            const uint64_t bits = (fmt2.dupWord >> fmt2.dupLane)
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
            fmt2.dupLane += static_cast<uint8_t>(L);
            ord += L;
        }
        rb.p = p;
        valueCnt = cnt;
        lastValue = last;
        decodeOrdinal = ord;
        fmt2.entriesRead = ord; // keep the per-value (eager) cursor in sync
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
            if (unlikely(eagerInfo.plain->p == eagerInfo.plain->end)) {
                if (hasPos && posBuffer.p != posBuffer.end) {
                    std::cerr << "Error: Info buffer is exhausted but position buffer is not. This should not happen." << std::endl;
                    exit(EXIT_FAILURE);
                }
                size_t readCnt = eagerInfo.plain->loadBuffer();
                if (readCnt == 0) {
                    fileCompleted = true;
                    break;
                }
            }

            valueBuffer[valueCnt].tInfo.taxId = *eagerInfo.plain->p++;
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

        while (valueCnt < valueBufferSize && eagerInfo.readCount < totalValueNum) {
            if (unlikely(eagerInfo.lane >= VALUES_PER_WORD)) {
                if (unlikely(!loadPackedWord())) {
                    break;
                }
            }

            // Decode all remaining lanes from the current word before touching
            // the packed input buffer again. ID_BITS is a compile-time constant
            // in the common formats, so shifts and masks optimize well.
            while (valueCnt < valueBufferSize &&
                   eagerInfo.lane < VALUES_PER_WORD &&
                   eagerInfo.readCount < totalValueNum) {
                valueBuffer[valueCnt].tInfo.taxId =
                    static_cast<TaxID>((eagerInfo.word >> (eagerInfo.lane * ID_BITS)) & ID_MASK);
                valueBuffer[valueCnt].value = getNextMetamer();
                if (hasPos) {
                    valueBuffer[valueCnt].tInfo.pos = nextPos();
                }
                ++valueCnt;
                ++eagerInfo.lane;
                ++eagerInfo.readCount;
            }
        }
        if (unlikely(eagerInfo.readCount >= totalValueNum)) {
            fileCompleted = true;
        }
    }

    void fillValueBufferPackedGeneric() {
        while (valueCnt < valueBufferSize && eagerInfo.readCount < totalValueNum) {
            if (unlikely(eagerInfo.lane >= packedValuesPerWord)) {
                if (unlikely(!loadPackedWord())) {
                    break;
                }
            }
            while (valueCnt < valueBufferSize &&
                   eagerInfo.lane < packedValuesPerWord &&
                   eagerInfo.readCount < totalValueNum) {
                valueBuffer[valueCnt].tInfo.taxId =
                    static_cast<TaxID>((eagerInfo.word >> (eagerInfo.lane * packedIdBits)) & packedIdMask);
                valueBuffer[valueCnt].value = getNextMetamer();
                if (hasPos) {
                    valueBuffer[valueCnt].tInfo.pos = nextPos();
                }
                ++valueCnt;
                ++eagerInfo.lane;
                ++eagerInfo.readCount;
            }
        }
        if (unlikely(eagerInfo.readCount >= totalValueNum)) {
            fileCompleted = true;
        }
    }

    inline bool loadPackedWord() {
        if (unlikely(eagerInfo.packed->p >= eagerInfo.packed->end)) {
            if (eagerInfo.packed->loadBuffer() == 0) {
                fileCompleted = true;
                return false;
            }
        }
        eagerInfo.word = *eagerInfo.packed->p++;
        eagerInfo.lane = 0;
        return true;
    }

    void loadPackedInfoAt(size_t logicalOffset) {
        eagerInfo.readCount = logicalOffset;
        const size_t wordOffset = logicalOffset / packedValuesPerWord;
        const uint8_t targetLane = logicalOffset % packedValuesPerWord;
        eagerInfo.packed->loadBufferAt(wordOffset);

        // Starting exactly on a word boundary lets the normal refill path load
        // the word. Starting inside a word needs that word cached immediately.
        eagerInfo.word = 0;
        eagerInfo.lane = packedValuesPerWord;
        if (targetLane != 0) {
            loadPackedWord();
            eagerInfo.lane = targetLane;
        }
    }

    inline bool readNextPackedIdGeneric(uint32_t &taxId) {
        if (unlikely(eagerInfo.readCount >= totalValueNum)) {
            return false;
        }
        if (unlikely(eagerInfo.lane >= packedValuesPerWord && !loadPackedWord())) {
            return false;
        }
        taxId = static_cast<uint32_t>((eagerInfo.word >> (eagerInfo.lane * packedIdBits)) & packedIdMask);
        ++eagerInfo.lane;
        ++eagerInfo.readCount;
        return true;
    }

    template <uint8_t ID_BITS>
    inline bool readNextPackedId(uint32_t &taxId) {
        static constexpr uint8_t VALUES_PER_WORD = InfoIndex::WORD_BITS / ID_BITS;
        static constexpr uint64_t ID_MASK = (uint64_t{1} << ID_BITS) - 1;
        if (unlikely(eagerInfo.readCount >= totalValueNum)) {
            return false;
        }
        if (unlikely(eagerInfo.lane >= VALUES_PER_WORD && !loadPackedWord())) {
            return false;
        }
        taxId = static_cast<uint32_t>((eagerInfo.word >> (eagerInfo.lane * ID_BITS)) & ID_MASK);
        ++eagerInfo.lane;
        ++eagerInfo.readCount;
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
        if (unlikely(fmt2.entriesRead >= totalValueNum)) {
            return UINT64_MAX;
        }
        if (unlikely(fmt2.dupLane == 64)) {
            if (unlikely(fmt2.dupBits->p >= fmt2.dupBits->end)) {
                if (fmt2.dupBits->loadBuffer() == 0) {
                    return UINT64_MAX;
                }
            }
            fmt2.dupWord = *fmt2.dupBits->p++;
            fmt2.dupLane = 0;
        }
        const bool dup = (fmt2.dupWord >> fmt2.dupLane) & 1;
        ++fmt2.dupLane;
        ++fmt2.entriesRead;
        if (!dup) {
            if (unlikely(fmt2.deltaBytes->end - fmt2.deltaBytes->p < 10)) {
                size_t readCnt = fmt2.deltaBytes->loadBuffer(fmt2.deltaBytes->end - fmt2.deltaBytes->p);
                if (readCnt == 0) {
                    return UINT64_MAX;
                }
            }
            lastValue += decodeDelta7(fmt2.deltaBytes->p);
        }
        return lastValue;
    }

    uint64_t getNextMetamer() {
        if (unlikely(diffIdxFormat == 2)) {
            return getNextMetamerDedup();
        }
        if (unlikely(fmt0.buf->end - fmt0.buf->p < 5)) {
            size_t readCnt = fmt0.buf->loadBuffer(fmt0.buf->end - fmt0.buf->p);
            if (readCnt == 0) {
                return UINT64_MAX; // No more values
            }
        }

        uint16_t* p = fmt0.buf->p;
        uint64_t diffIn64bit = 0;
        uint16_t word;

        do {
            word = *p++;
            diffIn64bit = (diffIn64bit << 15) | (word & 0x7FFF);
        } while ((word & 0x8000) == 0);

        fmt0.buf->p = p;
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
            fmt2.deltaBytes = std::make_unique<ReadBuffer<uint8_t>>(deltaIdxFileName,
                                                                    readBufferSize * 2,
                                                                    prefetch);
            fmt2.dupBits = std::make_unique<ReadBuffer<uint64_t>>(
                dupBitsFileName(deltaIdxFileName), readBufferSize / 4, prefetch);
        } else {
            fmt0.buf = std::make_unique<ReadBuffer<uint16_t>>(deltaIdxFileName,
                                                                    readBufferSize,
                                                                    prefetch);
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
                fetch.words = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                         FETCH_WINDOW_WORDS,
                                                                         prefetch);
            } else {
                // readBufferSize is historically a count of 32-bit IDs. A half-size
                // uint64 buffer keeps roughly the same byte budget for packed data.
                const size_t wordBufferSize = std::max<size_t>(1, readBufferSize / 2);
                eagerInfo.packed = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                          wordBufferSize,
                                                                          prefetch);
                eagerInfo.lane = packedValuesPerWord;
            }
        } else {
            totalValueNum = FileUtil::getFileSize(infoFileName) / sizeof(TaxID);
            if (lazyInfo) {
                fetch.plain = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      FETCH_WINDOW_IDS,
                                                                      prefetch);
            } else {
                eagerInfo.plain = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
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
            fmt2.deltaBytes = std::make_unique<ReadBuffer<uint8_t>>(deltaIdxFileName,
                                                                    readBufferSize * 2,
                                                                    prefetch);
            fmt2.dupBits = std::make_unique<ReadBuffer<uint64_t>>(
                dupBitsFileName(deltaIdxFileName), readBufferSize / 4, prefetch);
        } else {
            fmt0.buf = std::make_unique<ReadBuffer<uint16_t>>(deltaIdxFileName,
                                                                    readBufferSize,
                                                                    prefetch);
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
                fetch.words = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                         FETCH_WINDOW_WORDS,
                                                                         prefetch);
            } else {
                const size_t wordBufferSize = std::max<size_t>(1, readBufferSize / 2);
                eagerInfo.packed = std::make_unique<ReadBuffer<uint64_t>>(infoFileName,
                                                                          wordBufferSize,
                                                                          prefetch);
                eagerInfo.lane = packedValuesPerWord;
            }
        } else {
            totalValueNum = FileUtil::getFileSize(infoFileName) / sizeof(TaxID);
            if (lazyInfo) {
                fetch.plain = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
                                                                      FETCH_WINDOW_IDS,
                                                                      prefetch);
            } else {
                eagerInfo.plain = std::make_unique<ReadBuffer<TaxID>>(infoFileName,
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
            fmt2.deltaBytes->loadBufferAt(offset.diffIdxOffset);
        } else {
            fmt0.buf->loadBufferAt(offset.diffIdxOffset);
        }
        if (diffIdxFormat == 2) {
            // The bitmap resumes at the entry AFTER the anchor k-mer: its
            // remaining duplicates carry bit 1 and re-emit ADkmer.
            const size_t bitPos = offset.infoIdxOffset;
            fmt2.dupBits->loadBufferAt(bitPos / 64);
            if (bitPos % 64 != 0 && fmt2.dupBits->p < fmt2.dupBits->end) {
                fmt2.dupWord = *fmt2.dupBits->p++;
                fmt2.dupLane = (uint8_t)(bitPos % 64);
            } else {
                fmt2.dupLane = 64; // next read loads a fresh word
            }
            fmt2.entriesRead = bitPos;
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
            eagerInfo.plain->loadBufferAt(infoOffset);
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
                valueBuffer[0].tInfo.taxId = *eagerInfo.plain->p++;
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
            if (startOrdinal != fetch.cursorOrdinal) {
                const size_t wordOffset = startOrdinal / packedValuesPerWord;
                const uint8_t targetLane = startOrdinal % packedValuesPerWord;
                const size_t bufWords = fetch.words->end - fetch.words->start;
                if (fetch.bufStartElem != SIZE_MAX
                    && wordOffset >= fetch.bufStartElem
                    && wordOffset < fetch.bufStartElem + bufWords) {
                    // Target is already buffered: reposition without a syscall.
                    fetch.words->p = fetch.words->start + (wordOffset - fetch.bufStartElem);
                } else {
                    // Cold seek: read only a small chunk; a dense region keeps
                    // extending via sequential refills below.
                    const size_t lastWord = (startOrdinal + n - 1) / packedValuesPerWord;
                    const size_t wordsNeeded = lastWord - wordOffset + 1;
                    fetch.words->loadBufferAt(wordOffset,
                                                  std::max(wordsNeeded, FETCH_SEEK_READ));
                    fetch.bufStartElem = wordOffset;
                }
                fetch.lane = packedValuesPerWord; // force a word load
                if (targetLane != 0) {
                    fetch.word = *fetch.words->p++;
                    fetch.lane = targetLane;
                }
            }
            for (size_t k = 0; k < n; ++k) {
                if (fetch.lane >= packedValuesPerWord) {
                    if (unlikely(fetch.words->p >= fetch.words->end)) {
                        fetch.bufStartElem += fetch.words->end - fetch.words->start;
                        fetch.words->loadBuffer();
                    }
                    fetch.word = *fetch.words->p++;
                    fetch.lane = 0;
                }
                out[k] = static_cast<uint32_t>(
                    (fetch.word >> (fetch.lane * packedIdBits)) & packedIdMask);
                ++fetch.lane;
            }
        } else {
            if (startOrdinal != fetch.cursorOrdinal) {
                const size_t bufIds = fetch.plain->end - fetch.plain->start;
                if (fetch.bufStartElem != SIZE_MAX
                    && startOrdinal >= fetch.bufStartElem
                    && startOrdinal < fetch.bufStartElem + bufIds) {
                    fetch.plain->p = fetch.plain->start + (startOrdinal - fetch.bufStartElem);
                } else {
                    fetch.plain->loadBufferAt(startOrdinal, std::max(n, FETCH_SEEK_READ));
                    fetch.bufStartElem = startOrdinal;
                }
            }
            for (size_t k = 0; k < n; ++k) {
                if (unlikely(fetch.plain->p >= fetch.plain->end)) {
                    fetch.bufStartElem += fetch.plain->end - fetch.plain->start;
                    fetch.plain->loadBuffer();
                }
                out[k] = static_cast<uint32_t>(*fetch.plain->p++);
            }
        }
        fetch.cursorOrdinal = startOrdinal + n;
    }

    // Lazy mode: read n positions starting at startOrdinal. Positions are
    // fixed-width uint16, 1:1 with info ordinals, so the same
    // continue-or-seek window logic as fetchInfos' plain path applies;
    // posBuffer doubles as the fetch window (nextPos() never runs in lazy
    // mode).
    void fetchPoss(size_t startOrdinal, size_t n, uint16_t *out) {
        CpuPhaseTimer timer(&tlsFetchNanos);
        if (startOrdinal != fetch.posCursorOrdinal) {
            const size_t bufElems = posBuffer.end - posBuffer.start;
            if (fetch.posBufStartElem != SIZE_MAX
                && startOrdinal >= fetch.posBufStartElem
                && startOrdinal < fetch.posBufStartElem + bufElems) {
                // Target is already buffered: reposition without a syscall.
                posBuffer.p = posBuffer.start + (startOrdinal - fetch.posBufStartElem);
            } else {
                posBuffer.loadBufferAt(startOrdinal, std::max(n, FETCH_SEEK_READ));
                fetch.posBufStartElem = startOrdinal;
            }
        }
        for (size_t k = 0; k < n; ++k) {
            if (unlikely(posBuffer.p >= posBuffer.end)) {
                fetch.posBufStartElem += posBuffer.end - posBuffer.start;
                posBuffer.loadBuffer();
            }
            out[k] = *posBuffer.p++;
        }
        fetch.posCursorOrdinal = startOrdinal + n;
    }

    Kmer  * getValueBuffer() {
        return valueBuffer;
    }

    size_t getValueCnt() const {
        return valueCnt;
    }
};
#endif // METABULI_DELTAIDXREADER_H
