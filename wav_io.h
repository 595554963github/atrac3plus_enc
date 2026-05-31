/*
 * WAV PCM I/O - header-only implementation
 * Combines PCM engine, WAV reader, and PCM I/O into a single file.
 *
 * Based on AtracDEnc by various contributors.
 * SPDX-License-Identifier: LGPL-2.1-or-later
 */

#pragma once

#include <vector>
#include <memory>
#include <exception>
#include <functional>
#include <cstdlib>
#include <iostream>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <cmath>
#include <algorithm>

// ============================================================================
// PCM Buffer
// ============================================================================

class TPCMBuffer {
    std::vector<float> Buf_;
    size_t NumChannels;
public:
    TPCMBuffer(uint16_t bufSize, size_t numChannels)
       : NumChannels(numChannels)
    {
        Buf_.resize((size_t)bufSize * numChannels);
    }

    size_t Size() { return Buf_.size() / NumChannels; }

    float* operator[](size_t pos) {
        size_t rpos = pos * NumChannels;
        if (rpos >= Buf_.size()) {
            std::cerr << "attempt to access out of buffer pos: " << pos << std::endl;
            std::abort();
        }
        return &Buf_[rpos];
    }

    const float* operator[](size_t pos) const {
        size_t rpos = pos * NumChannels;
        if (rpos >= Buf_.size()) {
            std::cerr << "attempt to access out of buffer pos: " << pos << std::endl;
            std::abort();
        }
        return &Buf_[rpos];
    }

    uint16_t Channels() const { return NumChannels; }

    void Zero(size_t pos, size_t len) {
        memset(&Buf_[pos*NumChannels], 0, len*NumChannels * sizeof(float));
    }
};

// ============================================================================
// PCM Reader/Writer interfaces
// ============================================================================

class IPCMReader {
public:
    virtual bool Read(TPCMBuffer& data, const uint32_t size) const = 0;
    virtual ~IPCMReader() {}
};

class IPCMWriter {
public:
    virtual void Write(const TPCMBuffer& data, const uint32_t size) const = 0;
    virtual ~IPCMWriter() {}
};

// ============================================================================
// PCM Engine
// ============================================================================

class TPCMEngine {
public:
    typedef std::unique_ptr<IPCMWriter> TWriterPtr;
    typedef std::unique_ptr<IPCMReader> TReaderPtr;
    struct ProcessMeta {
        const uint16_t Channels;
    };
private:
    TPCMBuffer Buffer;
    TWriterPtr Writer;
    TReaderPtr Reader;
    uint64_t Processed = 0;
    uint64_t ToDrain = 0;
public:
    TPCMEngine(uint16_t bufSize, size_t numChannels, TReaderPtr&& reader)
        : Buffer(bufSize, numChannels)
        , Reader(std::move(reader)) {}

    enum class EProcessResult {
        LOOK_AHEAD,
        PROCESSED,
    };

    typedef std::function<EProcessResult(float* data, const ProcessMeta& meta)> TProcessLambda;

    uint64_t ApplyProcess(size_t step, TProcessLambda lambda) {
        if (step > Buffer.Size()) {
            throw std::runtime_error("PCM buffer too small");
        }

        bool drain = false;
        if (Reader) {
            const uint32_t sizeToRead = Buffer.Size();
            const bool ok = Reader->Read(Buffer, sizeToRead);
            if (!ok) {
                if (ToDrain) {
                    drain = true;
                } else {
                    return Processed; // End of input
                }
            }
        }

        size_t lastPos = 0;
        ProcessMeta meta = {Buffer.Channels()};

        for (size_t i = 0; i + step <= Buffer.Size(); i+=step) {
            auto res = lambda(Buffer[i], meta);
            if (res == EProcessResult::PROCESSED) {
                lastPos += step;
                if (drain && ToDrain--) break;
            } else {
                ToDrain++;
            }
        }

        Processed += lastPos;
        return Processed;
    }
};

// ============================================================================
// WAV file reader (16-bit PCM, any sample rate)
// ============================================================================

namespace {

struct WavHeader {
    char riff[4];
    uint32_t fileSize;
    char wave[4];
    char fmt[4];
    uint32_t fmtSize;
    uint16_t audioFormat;
    uint16_t numChannels;
    uint32_t sampleRate;
    uint32_t byteRate;
    uint16_t blockAlign;
    uint16_t bitsPerSample;
};

class CWavReader : public IPCMReader {
    FILE* Fd;
    size_t Channels;
    size_t SampRate;
    size_t TotalSamples;
public:
    CWavReader(const std::string& path)
        : Fd(nullptr), Channels(0), SampRate(0), TotalSamples(0)
    {
        Fd = fopen(path.c_str(), "rb");
        if (!Fd) throw std::runtime_error("Cannot open WAV file: " + path);

        WavHeader hdr;
        if (fread(&hdr, sizeof(hdr), 1, Fd) != 1)
            throw std::runtime_error("Cannot read WAV header");

        if (memcmp(hdr.riff, "RIFF", 4) || memcmp(hdr.wave, "WAVE", 4))
            throw std::runtime_error("Not a valid WAV file");

        Channels = hdr.numChannels;
        SampRate = hdr.sampleRate;

        // Skip extra fmt bytes
        if (hdr.fmtSize > 16) {
            fseek(Fd, hdr.fmtSize - 16, SEEK_CUR);
        }

        // Find "data" chunk
        while (true) {
            char chunkId[4];
            uint32_t chunkSize;
            if (fread(chunkId, 4, 1, Fd) != 1)
                throw std::runtime_error("WAV: no data chunk");
            if (fread(&chunkSize, 4, 1, Fd) != 1)
                throw std::runtime_error("WAV: bad chunk size");
            if (memcmp(chunkId, "data", 4) == 0) {
                TotalSamples = chunkSize / (Channels * sizeof(int16_t));
                break;
            }
            fseek(Fd, chunkSize, SEEK_CUR);
        }
    }

    ~CWavReader() { if (Fd) fclose(Fd); }

    size_t GetChannelsNum() const { return Channels; }
    size_t GetSampleRate() const { return SampRate; }
    size_t GetTotalSamples() const { return TotalSamples; }

    bool Read(TPCMBuffer& buf, const uint32_t sz) const override {
        std::vector<int16_t> tmp(sz * Channels);
        size_t got = fread(tmp.data(), sizeof(int16_t), sz * Channels, Fd);
        size_t frames = got / Channels;
        if (frames == 0) return false;
        for (size_t i = 0; i < frames; i++) {
            for (size_t ch = 0; ch < Channels; ch++) {
                buf[i][ch] = tmp[i * Channels + ch] / 32768.0f;
            }
        }
        // Zero-fill if partial read
        for (size_t i = frames; i < sz; i++) {
            for (size_t ch = 0; ch < Channels; ch++) {
                buf[i][ch] = 0.0f;
            }
        }
        return true;
    }
};

} // anonymous namespace

// ============================================================================
// TWav - high-level WAV file wrapper
// ============================================================================

class TWav {
    std::unique_ptr<CWavReader> Reader;
public:
    TWav(const std::string& path)
        : Reader(std::make_unique<CWavReader>(path)) {}

    size_t GetChannelNum() const { return Reader->GetChannelsNum(); }
    size_t GetSampleRate() const { return Reader->GetSampleRate(); }
    uint64_t GetTotalSamples() const { return Reader->GetTotalSamples(); }

    IPCMReader* GetPCMReader() const {
        // Return a non-owning copy that delegates to our reader
        struct ReaderAdapter : public IPCMReader {
            CWavReader* R;
            ReaderAdapter(CWavReader* r) : R(r) {}
            bool Read(TPCMBuffer& data, const uint32_t size) const override {
                return R->Read(data, size);
            }
        };
        return new ReaderAdapter(Reader.get());
    }
};

typedef std::unique_ptr<TWav> TWavPtr;

// ============================================================================
// Processor interface (used by encoder)
// ============================================================================

class IProcessor {
public:
    virtual typename TPCMEngine::TProcessLambda GetLambda() = 0;
    virtual ~IProcessor() {}
};
