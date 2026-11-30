#pragma once

#include "qvariant.h"

namespace qtwrapper {

// The IlwisObjects type codes used by QVariant and QJsonValue, with the names and values of ilwistypes.h.
constexpr IlwisTypes itUNKNOWN = 0;
constexpr IlwisTypes itPOINT = 1ULL << 0;
constexpr IlwisTypes itLINE = 1ULL << 1;
constexpr IlwisTypes itPOLYGON = 1ULL << 2;
constexpr IlwisTypes itRASTER = 1ULL << 3;
constexpr IlwisTypes itNUMERICDOMAIN = 1ULL << 4;
constexpr IlwisTypes itITEMDOMAIN = 1ULL << 5;
constexpr IlwisTypes itCOORDDOMAIN = 1ULL << 6;
constexpr IlwisTypes itCOLORDOMAIN = 1ULL << 7;
constexpr IlwisTypes itTEXTDOMAIN = 1ULL << 8;
constexpr IlwisTypes itCONVENTIONALCOORDSYSTEM = 1ULL << 9;
constexpr IlwisTypes itORTHOCOORDSYSTEM = 1ULL << 10;
constexpr IlwisTypes itBOUNDSONLYCSY = 1ULL << 11;
constexpr IlwisTypes itELLIPSOID = 1ULL << 12;
constexpr IlwisTypes itPROJECTION = 1ULL << 13;
constexpr IlwisTypes itATTRIBUTETABLE = 1ULL << 14;
constexpr IlwisTypes itFLATTABLE = 1ULL << 15;
constexpr IlwisTypes itREPRESENTATION = 1ULL << 16;
constexpr IlwisTypes itGEOREF = 1ULL << 17;
constexpr IlwisTypes itSINGLEOPERATION = 1ULL << 18;
constexpr IlwisTypes itCATALOG = 1ULL << 19;
constexpr IlwisTypes itBOOL = 1ULL << 24;
constexpr IlwisTypes itINT8 = 1ULL << 25;
constexpr IlwisTypes itUINT8 = 1ULL << 26;
constexpr IlwisTypes itUINT16 = 1ULL << 27;
constexpr IlwisTypes itINT16 = 1ULL << 28;
constexpr IlwisTypes itUINT32 = 1ULL << 29;
constexpr IlwisTypes itINT32 = 1ULL << 30;
constexpr IlwisTypes itUINT64 = 1ULL << 31;
constexpr IlwisTypes itINT64 = 1ULL << 32;
constexpr IlwisTypes itFLOAT = 1ULL << 33;
constexpr IlwisTypes itDOUBLE = 1ULL << 34;
constexpr IlwisTypes itSTRING = 1ULL << 36;
constexpr IlwisTypes itDATE = 1ULL << 37;
constexpr IlwisTypes itTIME = 1ULL << 38;
constexpr IlwisTypes itDATETIME = itDATE | itTIME;
constexpr IlwisTypes itBINARY = 1ULL << 41;
constexpr IlwisTypes itURL = 1ULL << 43;
constexpr IlwisTypes itCOLLECTION = 1ULL << 53;
constexpr IlwisTypes itARRAY = 1ULL << 54;
constexpr IlwisTypes itWORKFLOW = 1ULL << 55;
constexpr IlwisTypes itSCRIPT = 1ULL << 59;
constexpr IlwisTypes itMODEL = 1ULL << 60;
constexpr IlwisTypes itCOMBINATIONMATRIX = 1ULL << 61;

constexpr IlwisTypes itCOVERAGE = itPOINT | itRASTER | itPOLYGON | itLINE;
constexpr IlwisTypes itFEATURE = itPOINT | itPOLYGON | itLINE;
constexpr IlwisTypes itCOORDSYSTEM = itCONVENTIONALCOORDSYSTEM | itORTHOCOORDSYSTEM | itBOUNDSONLYCSY;
constexpr IlwisTypes itTABLE = itFLATTABLE | itATTRIBUTETABLE;
constexpr IlwisTypes itOPERATIONMETADATA = itSINGLEOPERATION | itWORKFLOW;
constexpr IlwisTypes itDOMAIN = itNUMERICDOMAIN | itITEMDOMAIN | itCOORDDOMAIN | itCOLORDOMAIN | itTEXTDOMAIN;
constexpr IlwisTypes itILWISOBJECT = itCOVERAGE | itDOMAIN | itCOORDSYSTEM | itCATALOG | itELLIPSOID |
    itPROJECTION | itTABLE | itREPRESENTATION | itGEOREF | itOPERATIONMETADATA | itSCRIPT | itMODEL |
    itCOMBINATIONMATRIX;

} // namespace qtwrapper
