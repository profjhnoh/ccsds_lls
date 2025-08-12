#ifndef LDPCC_LDPCCODE_H
#define LDPCC_LDPCCODE_H

#include <vector>
#include <cstdint>
#include <memory> // std::unique_ptr을 위한 헤더

// LdpcCode.h에 추가

// 디코딩에 필요한 작업 메모리 구조체
struct LdpcWorkMemory
{
    std::vector<std::vector<float>> edge_mat;
    std::vector<std::vector<float>> last_edge_mat;
    std::vector<float> updated_llr;
    std::vector<uint8_t> temp_decoded_cw;

    void initialize(unsigned M, unsigned N, const std::vector<std::vector<unsigned>> &row_mat)
    {
        edge_mat.resize(M);
        last_edge_mat.resize(M);
        updated_llr.resize(N);
        temp_decoded_cw.resize(N);

        for (unsigned i_row = 0; i_row < M; ++i_row)
        {
            if (i_row < row_mat.size())
            {
                edge_mat[i_row].resize(row_mat[i_row].size(), 0.0f);
                last_edge_mat[i_row].resize(row_mat[i_row].size(), 0.0f);
            }
        }
    }

    void reset()
    {
        for (auto &row : edge_mat)
        {
            std::fill(row.begin(), row.end(), 0.0f);
        }
        for (auto &row : last_edge_mat)
        {
            std::fill(row.begin(), row.end(), 0.0f);
        }
        // updated_llr은 입력 LLR로 덮어씌워질 것이므로 초기화 불필요
        std::fill(temp_decoded_cw.begin(), temp_decoded_cw.end(), 0);
    }
};

class LdpcCode
{

private:
public:
    std::vector<std::vector<int8_t>> Hmatrix;

    unsigned _N;
    unsigned _K;
    unsigned _M;
    unsigned _Z;
    std::vector<std::vector<unsigned>> _column_mat;
    std::vector<std::vector<unsigned>> _row_mat;

    std::vector<std::vector<unsigned>> A_column_mat;
    std::vector<std::vector<unsigned>> A_row_mat;

    std::vector<std::vector<unsigned>> B_column_mat;
    std::vector<std::vector<unsigned>> B_row_mat;

    std::vector<std::vector<unsigned>> C_column_mat;
    std::vector<std::vector<unsigned>> C_row_mat;

    std::vector<std::vector<uint8_t>> Amatrix;
    std::vector<std::vector<uint8_t>> Bmatrix;
    std::vector<std::vector<uint8_t>> Cmatrix;

    void generate_compact_rep(const std::vector<std::vector<int8_t>> &baseH);
    void generate_Acompact_rep();
    void generate_Bcompact_rep();
    void generate_Acompact1_2_rep();
    void generate_Bcompact1_2_rep();
    void generate_Ccompact1_2_rep();

    void pcmatrix_ldpc(std::vector<std::vector<int8_t>> baseH);

    bool check_codeword(std::vector<uint8_t>);

    void load_CCSDS_ldpc(unsigned block_length, double rate_index);

    unsigned get_info_length() { return _K; };

    LdpcCode(unsigned block_length, unsigned info_length) : _N(block_length), _K(info_length), _Z(128)
    {
       if (info_length == 15360)
        {Hmatrix.resize(17920, std::vector<int8_t>(33280, 0));} // Coderate 1/2
        else if (info_length == 27648)
        {Hmatrix.resize(4608, std::vector<int8_t>(32256, 0));} // Coderate 9/10
        _M = _N - _K;

        // Initialize compact representation structures
        _column_mat.resize(_N);
        _row_mat.resize(_M);
    };

    std::vector<uint8_t> encode910(std::vector<uint8_t> info_bits);
    std::vector<uint8_t> encode12(std::vector<uint8_t> info_bits);

    // std::vector<uint8_t> decode(std::vector<float> llr, unsigned max_iter, bool min_sum);
    //  LdpcCode.h의 LdpcCode 클래스 내에 추가
    std::vector<uint8_t> decode(std::vector<float> llr_vec, unsigned max_iter, bool min_sum, LdpcWorkMemory *work_memory = nullptr);
};

#endif // LDPCC_LDPCCODE_H