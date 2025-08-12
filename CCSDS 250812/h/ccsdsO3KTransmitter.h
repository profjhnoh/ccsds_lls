
#include <vector>
#include <iostream>

using namespace std;

class ccsdsO3KTransmitter
{
private:
    /* data */
public:
    ccsdsO3KTransmitter(int _numTF,        
    int _numBytesInTF, 
    int _InfoSize,     
    int _RepeatFactor, 
    int *_ASM,          
    int _Intlv_N,      
    int _Intlv_K,      
    int _numSubFrames);
    ~ccsdsO3KTransmitter();
    size_t GenerateO3Ksymbols( bool * InputBits, bool * OutputBits);

    int numTF;
    int numBytesInTF;
    int InfoSize;
    int RepeatFactor;
    int * ASM;
    int Intlv_N;
    int Intlv_K;
    int numSubFrames;

};

