/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFInfoHeaderLine;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Compile the typed, record-level subset of vcflib's space-delimited filter language. */
final class VcfFilterExpression {
    private enum Kind { NUMBER, TEXT, PREDICATE }
    private interface Calculation { Object at(Record r, int alternate); }
    private record Node(Kind kind, Calculation calculation) {
        Object at(Record r, int alt) { return calculation.at(r, alt); }
        double number(Record r, int alt) { return (double) at(r,alt); }
        boolean test(Record r, int alt) { return (boolean) at(r,alt); }
    }

    static final class Record {
        private final String quality;
        private final String filter;
        private final Map<String,String> annotations = new HashMap<>();

        Record(String quality, String filter, String info) {
            this.quality = quality;
            this.filter = filter;
            if (!info.equals(".")) {
                for (String a : info.split(";", -1)) {
                    int split = a.indexOf('=');
                    String key = split < 0 ? a : a.substring(0,split);
                    if (key.isEmpty() || annotations.putIfAbsent(key, split < 0 ? "" : a.substring(split+1)) != null)
                        throw new IllegalArgumentException("Empty or repeated INFO key: " + key);
                }
            }
        }

        private Object field(String name, Kind kind, boolean perAlt, int alt) {
            String value = annotations.get(name);
            if (kind == Kind.PREDICATE) return value != null;
            if (value == null) return kind == Kind.NUMBER ? 0.0 : "";
            int from = 0;
            if (perAlt) {
                for (int i = 0; i < alt; i++) {
                    int comma = value.indexOf(',',from);
                    if (comma < 0) throw new IllegalArgumentException("INFO/" + name + " lacks a value for ALT " + (alt+1));
                    from = comma + 1;
                }
            }
            int comma = value.indexOf(',',from);
            String cell = value.substring(from, comma < 0 ? value.length() : comma);
            return kind == Kind.NUMBER ? numeric(cell, name) : cell;
        }
    }

    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String OPERATORS = "&|!<>=+-*/";
    private final List<String> tokens = new ArrayList<>();
    private final Map<String,VCFInfoHeaderLine> fields;
    private int pos;
    private final Node root;

    VcfFilterExpression(String expr, Map<String,VCFInfoHeaderLine> fields) {
        this.fields = fields;
        // vcflib recognizes a new operator or parenthesis only between operands.
        for (int i=0; i<expr.length();) {
            char c = expr.charAt(i);
            if (c==' ') { i++; continue; }
            if (c=='(' || c==')' || OPERATORS.indexOf(c)>=0) {
                tokens.add(Character.toString(c));
                i++;
            } else {
                int start=i++;
                while (i<expr.length() && expr.charAt(i)!=' ') i++;
                tokens.add(expr.substring(start,i));
            }
        }
        root = parse(1);
        if (pos != tokens.size() || root.kind != Kind.PREDICATE)
            throw new IllegalArgumentException("Expected one boolean predicate; separate operands, operators and parentheses with spaces: " + expr);
    }

    boolean passes(Record record, int alt) { return root.test(record,alt); }

    private static double numeric(String s, String name) {
        if (s.equals(".")) return 0;
        if (DECIMAL.matcher(s).matches()) {
            double d = Double.parseDouble(s);
            if (Double.isFinite(d)) return d;
        }
        throw new IllegalArgumentException("Invalid finite decimal for " + name + ": " + s);
    }

    private Node operand(String word) {
        VCFInfoHeaderLine h=fields.get(word);
        if (h != null) {
            Kind kind = switch (h.getType()) {
                case Integer, Float -> Kind.NUMBER;
                case String -> Kind.TEXT;
                case Character -> throw new IllegalArgumentException("Use filter-original for an INFO Type=Character predicate: " + word);
                case Flag -> Kind.PREDICATE;
            };
            boolean perAlt = h.getCountType()==VCFHeaderLineCount.A;
            return new Node(kind,(r,i)->r.field(word,kind,perAlt,i));
        }
        if (word.equals("QUAL")) return new Node(Kind.NUMBER,(r,i)->numeric(r.quality, "QUAL"));
        if (word.equals("FILTER")) return new Node(Kind.TEXT,(r,i)->r.filter);
        if (word.equals(".") || DECIMAL.matcher(word).matches()) {
            double v=numeric(word, "literal");
            return new Node(Kind.NUMBER,(r,i)->v);
        }
        if (word.chars().anyMatch(x->Character.isWhitespace(x) || "()!&|=<>".indexOf(x)>=0))
            throw new IllegalArgumentException("Separate filter tokens with spaces: " + word);
        return new Node(Kind.TEXT,(r,i)->word);
    }

    private Node parse(int minimum) {
        if (pos==tokens.size()) throw new IllegalArgumentException("Missing filter operand");
        String t=tokens.get(pos++);
        Node left;
        if (t.equals("!")) {
            Node sub=parse(6);
            require(sub,Kind.PREDICATE,t);
            left=new Node(Kind.PREDICATE,(r,i)->!sub.test(r,i));
        } else if (t.equals("(")) {
            left=parse(1);
            if (pos==tokens.size() || !tokens.get(pos++).equals(")"))
                throw new IllegalArgumentException("Unclosed predicate parenthesis");
        } else {
            if (t.equals(")") || precedence(t)>0) throw new IllegalArgumentException("Missing operand before " + t);
            left=operand(t);
        }
        while (pos<tokens.size() && precedence(tokens.get(pos))>=minimum) {
            String op=tokens.get(pos++);
            Node right=parse(precedence(op)+1);
            left=binary(op,left,right);
        }
        return left;
    }

    private static int precedence(String op) {
        return switch(op) {
            case "*","/" -> 8;
            case "+","-" -> 7;
            case "=","<",">" -> 5;
            case "&" -> 4;
            case "|" -> 3;
            default -> 0;
        };
    }

    private static void require(Node node,Kind needed,String op) {
        if (node.kind!=needed) throw new IllegalArgumentException("Operator " + op + " expects " + needed
                + "; verify space-delimited syntax and INFO header types");
    }

    private static Node binary(String op,Node l,Node r) {
        if (op.equals("&") || op.equals("|")) {
            require(l,Kind.PREDICATE,op); require(r,Kind.PREDICATE,op);
            return new Node(Kind.PREDICATE,(v,i)->op.equals("&")
                    ? l.test(v,i) & r.test(v,i) : l.test(v,i) | r.test(v,i));
        }
        if (op.equals("=")) {
            if (l.kind!=r.kind) throw new IllegalArgumentException("Use two expressions of the same type for native equality; use filter-original for mixed-type coercion");
            if (l.kind==Kind.NUMBER) return new Node(Kind.PREDICATE,(v,i)->l.number(v,i)==r.number(v,i));
            return new Node(Kind.PREDICATE,(v,i)->l.at(v,i).equals(r.at(v,i)));
        }
        require(l,Kind.NUMBER,op); require(r,Kind.NUMBER,op);
        return switch(op) {
            case ">" -> new Node(Kind.PREDICATE,(v,i)->l.number(v,i)>r.number(v,i));
            case "<" -> new Node(Kind.PREDICATE,(v,i)->l.number(v,i)<r.number(v,i));
            case "+" -> new Node(Kind.NUMBER,(v,i)->l.number(v,i)+r.number(v,i));
            case "-" -> new Node(Kind.NUMBER,(v,i)->l.number(v,i)-r.number(v,i));
            case "*" -> new Node(Kind.NUMBER,(v,i)->l.number(v,i)*r.number(v,i));
            case "/" -> new Node(Kind.NUMBER,(v,i)->l.number(v,i)/r.number(v,i));
            default -> throw new IllegalArgumentException("Unsupported operator " + op);
        };
    }
}
