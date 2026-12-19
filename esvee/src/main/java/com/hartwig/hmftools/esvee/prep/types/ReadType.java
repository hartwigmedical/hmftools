package com.hartwig.hmftools.esvee.prep.types;

public enum ReadType
{
    NO_SUPPORT, // a concordant local pair unlinked to any junction
    CANDIDATE_SUPPORT, // the mate of a remote read which may be junction or support, to be confirmed later
    SUPPORT, // read supports a junction without overlapping it eg as discordant
    EXACT_SUPPORT, // read overlaps junction exactly without being sufficient itself to establish a junction
    JUNCTION, // read satisifies conditions to establish a junction
    REMOTE_SUPPORT; // initially candidate support but later matched with a known junction or support read

    public static int rank(final ReadType type)
    {
        switch(type)
        {
            case JUNCTION: return 7;
            case EXACT_SUPPORT: return 6;
            case SUPPORT: return 5;
            case CANDIDATE_SUPPORT: return 4;
            case NO_SUPPORT: return 0;
            default: return 0;
        }

    }
}
