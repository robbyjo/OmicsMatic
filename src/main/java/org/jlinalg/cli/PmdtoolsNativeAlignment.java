/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.regex.Pattern;

/** Reference reconstruction as performed by PMDtools 0.60 on SAM MD fields. */
final class PmdtoolsNativeAlignment {
    private static final Pattern CIGAR = Pattern.compile("(\\d+)([A-Z])");
    record Oriented(String read, String reference, String qualities) {}

    private PmdtoolsNativeAlignment() {}

    static Oriented orient(String read, String qualities, String md, String cigar, boolean reverse) throws IOException {
        if (read.length() != qualities.length()) throw new IOException("SAM sequence and quality lengths differ");
        boolean gapped = cigar.indexOf('I') >= 0 || cigar.indexOf('S') >= 0;
        boolean[] skipped = new boolean[read.length()];
        int deletions = 0, cursor = 0;
        var cigarFields = CIGAR.matcher(cigar);
        while (cigarFields.find()) {
            int n = length(cigarFields.group(1));
            char op = cigarFields.group(2).charAt(0);
            if (op == 'D') deletions = Math.addExact(deletions,n);
            if (op == 'I' || op == 'S') {
                int end = Math.min(read.length(), Math.addExact(cursor,n));
                if (cursor < end) java.util.Arrays.fill(skipped,cursor,end,true);
            }
            // 0.60 advances this cursor for D as well, observable when D precedes I/S.
            cursor = Math.addExact(cursor,n);
        }

        StringBuilder mdAlignment = new StringBuilder();
        StringBuilder ungapped = new StringBuilder();
        int query = 0, limit = Math.addExact(read.length(),deletions);
        for (int i=0; i<md.length();) {
            char a=md.charAt(i);
            if (a>='0' && a<='9') {
                int end=i+1;
                while (end<md.length() && md.charAt(end)>='0' && md.charAt(end)<='9') end++;
                int n=length(md.substring(i,end));
                if (n>read.length()-query || n>limit-mdAlignment.length())
                    throw new IOException("MD match length exceeds the SAM query or alignment");
                if (gapped) mdAlignment.append(".".repeat(n));
                else {
                    ungapped.append(read,query,query+n);
                }
                query+=n; i=end;
            } else {
                boolean deletion=a=='^';
                if (deletion) i++;
                int from=i;
                while (i<md.length() && isLetter(md.charAt(i))) i++;
                if (i==from) throw new IOException("Invalid letter or deletion in SAM MD field");
                if (!deletion) {
                    if (i-from>read.length()-query) throw new IOException("MD mismatch count exceeds the SAM query length");
                    query+=i-from;
                    if (!gapped) ungapped.append(md,from,i);
                }
                if (gapped) {
                    if (i-from>limit-mdAlignment.length()) throw new IOException("MD field exceeds the SAM alignment");
                    mdAlignment.append(md,from,i);
                }
            }
        }
        String ref;
        if (gapped) {
            StringBuilder aligned=new StringBuilder(read.length());
            int j=0;
            for (int i=0;i<read.length();i++) {
                if (skipped[i]) {
                    aligned.append('-');
                } else {
                    if (j>=mdAlignment.length()) throw new IOException("MD and CIGAR cannot reconstruct every query position");
                    char a=mdAlignment.charAt(j++);
                    aligned.append(a=='.' ? read.charAt(i) : a);
                }
            }
            ref=aligned.toString();
        } else {
            if (ungapped.length()!=read.length()) throw new IOException("MD field does not account for all query bases");
            ref=ungapped.toString();
        }
        if (!reverse) return new Oriented(read,ref,qualities);
        String orientedRead=complementReverse(read), orientedRef=complementReverse(ref);
        return new Oriented(orientedRead,orientedRef,new StringBuilder(qualities).reverse().toString());
    }

    private static boolean isLetter(char ch) {
        return (ch>='A' && ch<='Z') || (ch>='a' && ch<='z');
    }

    private static int length(String field) throws IOException {
        try { return Integer.parseInt(field); }
        catch (NumberFormatException e) { throw new IOException("CIGAR or MD count outside the supported integer range",e); }
    }

    private static String complementReverse(String s) throws IOException {
        StringBuilder out=new StringBuilder(s.length());
        for (int i=s.length()-1;i>=0;i--) {
            char b=s.charAt(i);
            out.append(switch (b) {
                case 'A' -> 'T'; case 'T' -> 'A'; case 'G' -> 'C'; case 'C' -> 'G';
                case 'a' -> 't'; case 't' -> 'a'; case 'g' -> 'c'; case 'c' -> 'g';
                case 'N','Y','R','-' -> b;
                default -> throw new IOException("Unsupported reverse-strand base " + b +
                        ": PMDtools 0.60 would drop it and shift read coordinates. Normalize ambiguity codes to N.");
            });
        }
        return out.toString();
    }
}
