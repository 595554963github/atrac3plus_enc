#pragma once

#include "compressed_io.h"
#include <string>
#include <cstdint>
#include <cstdio>

class TAt3Riff : public ICompressedOutput {
    FILE* File;
    uint32_t DataChunkSize;
    uint32_t NumFrames;
    uint16_t NumChannels;
    uint32_t SamplesPerFrame;
    uint32_t BytesPerFrame;

    static void WriteLE32(FILE* f, uint32_t v);
    static void WriteLE16(FILE* f, uint16_t v);
    static void WriteFourCC(FILE* f, const char* cc);
    void WriteHeader();
    void Finalize();

public:
    TAt3Riff(const std::string& filename, uint16_t channels, uint32_t framesize);
#ifdef _WIN32
    TAt3Riff(const std::wstring& filename, uint16_t channels, uint32_t framesize);
#endif
    ~TAt3Riff();

    void WriteFrame(std::vector<char> data) override;
    std::string GetName() const override;
    size_t GetChannelNum() const override;
};