
#include "generateGoldCode.h"
#include <vector>

void generateGoldCode(int CaseA, std::vector<bool>& goldCode)
{
    bool goldCodeA_2[11] = {false, false, false, false, false, false, false, false, false, true, false}; 
    bool goldCodeA_4[11] = {false, false, false, false, false, false, false, false, true, false, false};   
    bool goldCodeA_6[11] = {false, false, false, false, false, false, false, false, true, true, false};   
    bool goldCodeA_8[11] = {false, false, false, false, false, false, false, true, false, false, false};   
    bool goldCodeA_10[11] = {false, false, false, false, false, false, false, true, false, true, false}; 
    bool goldCodeA_12[11] = {false, false, false, false, false, false, false, true, true, false, false}; 
    bool goldCodeA_14[11] = {false, false, false, false, false, false, false, true, true, true, false}; 
    bool goldCodeA_16[11] = {false, false, false, false, false, false, true, false, false, false, false}; 
    bool goldCodeA_130[11] = {false, false, false, true, false, false, false, false, false, true, false};
    bool goldCodeA[11];
    bool goldCodeB[11] = {false, false, false, false, false, false, false, false, false, false, true}; // 초기화

    // CaseA에 따라 goldCodeA의 초깃값 설정
    switch (CaseA) 
    {
        case 2:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_2[i];
            break;
        case 4:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_4[i];
            break;
        case 6:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_6[i];
            break;
        case 8:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_8[i];
            break;
        case 10:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_10[i];
            break;  
        case 12:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_12[i];
            break;
        case 14:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_14[i];
            break;
        case 16:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_16[i];
            break;
        case 130:
            for (int i = 0; i < 11; ++i)
                goldCodeA[i] = goldCodeA_130[i];
            break;
    }

    for (int i = 0; i < 2047; ++i) 
    {   
        goldCode[i] = goldCodeA[10] ^ goldCodeB[10];
        
        bool newbit_GCA = goldCodeA[10] ^ goldCodeA[1];
        bool newbit_GCB = goldCodeB[10] ^ goldCodeB[4] ^ goldCodeB[2] ^ goldCodeB[0]; 

        for (int j = 9; j >= 0; --j)
        {
            goldCodeA[j+1] = goldCodeA[j]; 
            goldCodeB[j+1] = goldCodeB[j]; 
        }
        goldCodeA[0] = newbit_GCA;
        goldCodeB[0] = newbit_GCB;   
    }

    goldCode[2047] = false;
}
