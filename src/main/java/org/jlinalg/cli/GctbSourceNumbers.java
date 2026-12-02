/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Locale;
import java.util.regex.Pattern;

/** C-locale atof followed by the upstream float assignment; raw tokens stay separate. */
final class GctbSourceNumbers {
    private GctbSourceNumbers(){ }
    private static final Pattern PREFIX=Pattern.compile(
        "[+-]?(?:0x(?:[0-9a-f]+(?:\\.[0-9a-f]*)?|\\.[0-9a-f]+)(?:p[+-]?[0-9]+)?|(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:e[+-]?[0-9]+)?|infinity|inf|nan(?:\\([a-z0-9_]*\\))?)",
        Pattern.CASE_INSENSITIVE);
    record Value(float value,boolean discardedOrUnrecognizedText){ }
    static Value atof(String token){
        var match=PREFIX.matcher(token);
        if(!match.lookingAt())return new Value(0,true);
        String prefix=match.group(),lower=prefix.toLowerCase(Locale.ROOT);double value;
        String unsigned=lower.startsWith("-")||lower.startsWith("+")?lower.substring(1):lower;
        if(unsigned.startsWith("nan"))value=Double.NaN;
        else if(unsigned.startsWith("inf"))value=lower.startsWith("-")?Double.NEGATIVE_INFINITY:Double.POSITIVE_INFINITY;
        else{
            if(unsigned.startsWith("0x")&&!lower.contains("p"))prefix+="p0";
            value=Double.parseDouble(prefix);
        }
        return new Value((float)value,match.end()!=token.length());
    }
}
