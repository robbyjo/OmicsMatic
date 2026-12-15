/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.function.DoubleUnaryOperator;
import java.util.regex.Pattern;
import org.apache.commons.math3.special.Erf;

/** Scalar arithmetic only; accepts MATLAB elementwise operators and column notation. */
final class MatlabNonlinearFormula {
    interface Value { double at(double[] b, double[] x); }
    private static final Pattern NUMBER = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private final String s;
    private final int parameters, predictors;
    private int pos, depth;

    private MatlabNonlinearFormula(String formula, int nb, int nx) {
        s = formula.replaceAll("\\s+", "").replaceFirst("^@\\(b,x\\)", "")
                .replaceAll("b\\(([1-9][0-9]*)\\)", "b$1")
                .replaceAll("x\\(:,([1-9][0-9]*)\\)", "x$1")
                .replace(".*","*").replace("./","/").replace(".^","^");
        parameters = nb;
        predictors = nx;
    }

    static Value compile(String s, int nb, int nx) {
        if (s.length() > 4096) throw new IllegalArgumentException("Formula exceeds 4096 characters");
        var p = new MatlabNonlinearFormula(s,nb,nx);
        Value result = p.expression();
        if (p.pos != p.s.length()) throw p.invalid("Unexpected token");
        return result;
    }

    private Value expression() {
        Value v = term();
        while (true) {
            Value a = v;
            if (take('+')) { Value b = term(); v = (beta,x) -> a.at(beta,x) + b.at(beta,x); }
            else if (take('-')) { Value b = term(); v = (beta,x) -> a.at(beta,x) - b.at(beta,x); }
            else return v;
        }
    }

    private Value term() {
        Value v = signed();
        while (true) {
            Value a = v;
            if (take('*')) { Value b = signed(); v = (beta,x) -> a.at(beta,x)*b.at(beta,x); }
            else if (take('/')) { Value b = signed(); v = (beta,x) -> a.at(beta,x)/b.at(beta,x); }
            else return v;
        }
    }

    private Value signed() {
        boolean negative = unarySign();
        Value value = atom();
        boolean chained = false;
        while (take('^')) {
            boolean signedExponent = pos < s.length() && (s.charAt(pos) == '-' || s.charAt(pos) == '+');
            boolean negateExponent = unarySign();
            Value left = value, exponent = atom();
            if (signedExponent && (chained || (pos < s.length() && s.charAt(pos) == '^')))
                throw invalid("Parenthesize a signed exponent in a chain of powers");
            value = negateExponent ? (b,x) -> Math.pow(left.at(b,x),-exponent.at(b,x))
                                   : (b,x) -> Math.pow(left.at(b,x),exponent.at(b,x));
            chained = true;
        }
        Value result = value;
        return negative ? (b,x) -> -result.at(b,x) : result;
    }

    private boolean unarySign() {
        boolean negative = false;
        while (pos < s.length()) {
            if (take('-')) negative = !negative;
            else if (!take('+')) break;
        }
        return negative;
    }

    private Value atom() {
        if (take('(')) return parenthesized();
        var m = NUMBER.matcher(s).region(pos,s.length());
        if (m.lookingAt()) {
            double value = Double.parseDouble(m.group()); pos = m.end();
            return (b,x) -> value;
        }
        int start = pos;
        while (pos < s.length() && Character.isLetterOrDigit(s.charAt(pos))) pos++;
        String name = s.substring(start,pos);
        if (name.matches("[bx][1-9][0-9]*")) {
            int i = Integer.parseInt(name.substring(1))-1;
            boolean beta = name.charAt(0) == 'b';
            if (i >= (beta ? parameters : predictors)) throw invalid("Unknown " + name);
            return beta ? (b,x) -> b[i] : (b,x) -> x[i];
        }
        if (!take('(')) throw invalid("Expected a number, predictor, coefficient or function");
        DoubleUnaryOperator op = switch (name) {
            case "exp" -> Math::exp;
            case "log" -> Math::log;
            case "sqrt" -> Math::sqrt;
            case "erf" -> Erf::erf;
            case "sin" -> Math::sin;
            case "cos" -> Math::cos;
            default -> throw invalid("Unknown function " + name);
        };
        Value arg = parenthesized();
        return (b,x) -> op.applyAsDouble(arg.at(b,x));
    }

    private Value parenthesized() {
        if (++depth > 128) throw invalid("Excessively nested formula");
        Value v = expression();
        depth--;
        if (!take(')')) throw invalid("Missing closing parenthesis");
        return v;
    }

    private boolean take(char c) {
        if (pos >= s.length() || s.charAt(pos) != c) return false;
        pos++;
        return true;
    }

    private IllegalArgumentException invalid(String detail) {
        return new IllegalArgumentException(detail + " at formula position " + (pos + 1));
    }
}
