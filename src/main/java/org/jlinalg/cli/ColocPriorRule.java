/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.regex.Pattern;

/** Parse a scalar coloc decision once, without executing R or accepting arbitrary names. */
final class ColocPriorRule {
    private interface Expr {}
    private interface Numeric extends Expr { double value(double[] h); }
    private interface Logical extends Expr { Decision value(double[] h); }

    // R's elementwise logical operators can resolve an unknown comparison.
    private enum Decision {
        PASS, FAIL, UNKNOWN;

        Decision and(Decision other) {
            if (this == FAIL || other == FAIL) return FAIL;
            return this == PASS && other == PASS ? PASS : UNKNOWN;
        }

        Decision or(Decision other) {
            if (this == PASS || other == PASS) return PASS;
            return this == FAIL && other == FAIL ? FAIL : UNKNOWN;
        }
    }

    private final Logical decision;

    private ColocPriorRule(Logical decision) {
        this.decision = decision;
    }

    static ColocPriorRule parse(String rule) {
        if (rule == null || rule.length() > 1024 || rule.isBlank())
            throw new IllegalArgumentException("Supply a nonempty decision rule of at most 1024 characters");
        Parser parser = new Parser(rule);
        Expr expression = parser.expression(1, 0);
        parser.spaces();
        if (parser.at != rule.length()) throw parser.error("Unexpected token");
        if (!(expression instanceof Logical check) || !parser.hasHypothesis)
            throw parser.error("Compare a posterior H0 through H4, for example H4 > 0.8");
        return new ColocPriorRule(check);
    }

    boolean test(double[] h) {
        if (h == null || h.length != 5)
            throw new IllegalArgumentException("Supply all five posteriors H0 through H4");
        for (double p : h) {
            if (!Double.isFinite(p))
                throw new IllegalArgumentException("The decision rule requires finite posterior values");
        }
        return switch (decision.value(h)) {
            case PASS -> true;
            case FAIL -> false;
            case UNKNOWN -> throw new IllegalArgumentException(
                    "Indeterminate decision rule. Check for 0/0 or another undefined ratio");
        };
    }

    private static final class Parser {
        private static final Pattern NUMBER = Pattern.compile(
                "(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
        private static final String[] OPS = {"<=", ">=", "==", "!=", "<", ">", "+", "-", "*", "/", "&", "|"};
        private final String text;
        private int at, nodes;
        private boolean hasHypothesis;

        Parser(String text) {
            this.text = text;
        }

        private IllegalArgumentException error(String message) {
            return new IllegalArgumentException("Invalid decision rule near character " + (at + 1) + ". " + message);
        }

        private void spaces() {
            while (at < text.length() && (text.charAt(at) == ' ' || text.charAt(at) == '\t')) at++;
        }

        private void node() {
            if (++nodes > 128) throw error("Use at most 128 terms and operators combined");
        }

        private String operator() {
            spaces();
            if (text.startsWith("<-", at)) throw error("Assignment is forbidden. Write < - for a negative bound");
            for (String op : OPS) if (text.startsWith(op, at)) return op;
            return "";
        }

        private static int precedence(String op) {
            return switch (op) {
                case "|" -> 1;
                case "&" -> 2;
                case "<", "<=", ">", ">=", "==", "!=" -> 3;
                case "+", "-" -> 4;
                case "*", "/" -> 5;
                default -> 0;
            };
        }

        // Left-associative arithmetic and logic. Chained comparisons fail the numeric type check.
        private Expr expression(int minPrecedence, int depth) {
            Expr left = primary(depth);
            while (true) {
                String op = operator();
                int priority = precedence(op);
                if (priority < minPrecedence) return left;
                at += op.length();
                node();
                Expr right = expression(priority + 1, depth);
                left = combine(left, op, right);
            }
        }

        private Expr primary(int depth) {
            if (depth > 32) throw error("Limit parentheses and unary signs to 32 levels");
            spaces();
            node();
            if (at == text.length()) throw error("Missing operand");
            char c = text.charAt(at);
            if (c == '(') {
                at++;
                Expr nested = expression(1, depth + 1);
                spaces();
                if (at == text.length() || text.charAt(at) != ')') throw error("Missing closing parenthesis");
                at++;
                return nested;
            }
            if (c == '-' || c == '+') {
                at++;
                if (!(primary(depth + 1) instanceof Numeric operand)) throw error("A sign requires a number");
                return (Numeric) h -> c == '-' ? -operand.value(h) : operand.value(h);
            }
            if (c == 'H' && at + 1 < text.length()) {
                int index = text.charAt(at + 1) - '0';
                if (index < 0 || index > 4) throw error("Use H0 through H4");
                at += 2;
                hasHypothesis = true;
                return (Numeric) h -> h[index];
            }
            var match = NUMBER.matcher(text).region(at, text.length());
            if (!match.lookingAt()) throw error("Expected H0 through H4, a decimal or parentheses");
            double value = Double.parseDouble(match.group());
            if (!Double.isFinite(value)) throw error("Use a finite decimal constant");
            if (value == 0) {
                // Detect nonzero thresholds that became zero on conversion to a double.
                for (int i = at; i < match.end(); i++) {
                    char digit = text.charAt(i);
                    if (digit == 'e' || digit == 'E') break;
                    if (digit >= '1' && digit <= '9') throw error("Decimal constant underflows to zero");
                }
            }
            at = match.end();
            return (Numeric) h -> value;
        }

        private Expr combine(Expr left, String op, Expr right) {
            if (op.equals("&") || op.equals("|")) {
                if (!(left instanceof Logical a) || !(right instanceof Logical b))
                    throw error("Both operands of " + op + " must be comparisons or logical expressions");
                if (op.equals("&")) return (Logical) h -> a.value(h).and(b.value(h));
                return (Logical) h -> a.value(h).or(b.value(h));
            }
            if (!(left instanceof Numeric a) || !(right instanceof Numeric b))
                throw error("Both operands of " + op + " must be numeric");
            return switch (op) {
                case "+" -> (Numeric) h -> a.value(h) + b.value(h);
                case "-" -> (Numeric) h -> a.value(h) - b.value(h);
                case "*" -> (Numeric) h -> a.value(h) * b.value(h);
                case "/" -> (Numeric) h -> a.value(h) / b.value(h);
                default -> (Logical) h -> compare(a.value(h), op, b.value(h));
            };
        }

        private static Decision compare(double a, String op, double b) {
            if (Double.isNaN(a) || Double.isNaN(b)) return Decision.UNKNOWN;
            boolean pass = switch (op) {
                case ">" -> a > b;
                case "<" -> a < b;
                case ">=" -> a >= b;
                case "<=" -> a <= b;
                case "==" -> a == b;
                case "!=" -> a != b;
                default -> throw new AssertionError(op);
            };
            return pass ? Decision.PASS : Decision.FAIL;
        }
    }
}
