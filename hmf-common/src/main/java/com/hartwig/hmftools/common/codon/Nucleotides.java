package com.hartwig.hmftools.common.codon;

public final class Nucleotides
{
    public static final char DNA_A_BASE = 'A';
    public static final byte DNA_A_BYTE = 65;

    public static final char DNA_C_BASE = 'C';
    public static final byte DNA_C_BYTE = 67;

    public static final char DNA_G_BASE = 'G';
    public static final byte DNA_G_BYTE = 71;

    public static final char DNA_T_BASE = 'T';
    public static final byte DNA_T_BYTE = 84;

    public static final char[] DNA_BASES = {DNA_A_BASE, DNA_C_BASE, DNA_G_BASE, DNA_T_BASE};
    public static final byte[] DNA_BASE_BYTES = { DNA_A_BYTE, DNA_C_BYTE, DNA_G_BYTE, DNA_T_BYTE };

    public static final char DNA_N_BASE = 'N';
    public static final byte DNA_N_BYTE = 78;

    public static char swapDnaBase(final char base)
    {
        if(base == DNA_A_BASE) return DNA_T_BASE;
        if(base == DNA_T_BASE) return DNA_A_BASE;
        if(base == DNA_C_BASE) return DNA_G_BASE;
        if(base == DNA_G_BASE) return DNA_C_BASE;
        return base;
    }

    public static byte swapDnaBase(final byte base) { return (byte)swapDnaBase((char)base); }

    public static int baseIndex(final byte base)
    {
        if(base == DNA_A_BYTE) return 0;
        if(base == DNA_C_BYTE) return 1;
        if(base == DNA_G_BYTE) return 2;
        if(base == DNA_T_BYTE) return 3;
        if(base == DNA_N_BYTE) return 4;

        return -1;
    }

    public static int baseIndex(final char base)
    {
        if(base == DNA_A_BASE) return 0;
        if(base == DNA_C_BASE) return 1;
        if(base == DNA_G_BASE) return 2;
        if(base == DNA_T_BASE) return 3;
        if(base == DNA_N_BASE) return 4;

        return -1;
    }

    public static String swapDnaBase(final String base) { return String.valueOf(swapDnaBase(base.charAt(0))); }

    public static char complement(final char base)
    {
        return swapDnaBase(base);
    }

    public static boolean isValidDnaBase(final char base)
    {
        return base == DNA_A_BASE || base == DNA_C_BASE || base == DNA_G_BASE || base == DNA_T_BASE;
    }

    public static boolean isValidDnaBase(final byte base)
    {
        return base == DNA_A_BYTE || base == DNA_C_BYTE || base == DNA_G_BYTE || base == DNA_T_BYTE;
    }

    public static String reverseComplementBases(final String bases)
    {
        // reverse and swap base pairs
        StringBuilder newBases = new StringBuilder();

        for(int i = bases.length() - 1; i >= 0; i--)
        {
            newBases.append(swapDnaBase(bases.charAt(i)));
        }

        return newBases.toString();
    }

    public static byte[] reverseComplementBases(final byte[] bases)
    {
        byte[] newBases = new byte[bases.length];

        for(int i = 0; i < bases.length; ++i)
        {
            newBases[i] = swapDnaBase(bases[bases.length - 1 - i]);
        }

        return newBases;
    }

    public static void reverseComplementBasesInPlace(byte[] bases, int start, int length)
    {
        for(int i = start, j = start + length - 1; i < j; ++i, --j)
        {
            byte temp = bases[i];
            bases[i] = swapDnaBase(bases[j]);
            bases[j] = swapDnaBase(temp);
        }
        if(length % 2 == 1)
        {
            int middle = start + length / 2;
            bases[middle] = swapDnaBase(bases[middle]);
        }
    }
}
