/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.methylation;

import java.util.Objects;
import java.util.Optional;
import java.util.function.DoubleBinaryOperator;
import jdistlib.Normal;

/**
 * Scalar arithmetic used by minfi's MethylSet and RatioSet accessors.
 * Inputs are already prepared intensities or ratios, not raw IDAT measurements.
 * This class performs no array normalization, probe selection or model fitting.
 * Original zero divisions, infinities, missing values and overflow remain visible.
 */
public final class MinfiValues {
    private static final double LOG_2 = StrictMath.log(2.0);
    private MinfiValues() { }

    /** NA and NaN are distinct source markers; neither denotes a finite zero. */
    public record Value(double number, boolean na) {
        public Value {
            if (na && !Double.isNaN(number)) throw new IllegalArgumentException("NA requires a missing numeric value");
        }
        public static Value of(double number) { return new Value(number, false); }
        public static Value missing() { return new Value(Double.NaN, true); }
        public static Value parse(String token) {
            return switch (token) {
                case "NA" -> missing();
                case "NaN" -> of(Double.NaN);
                case "Inf" -> of(Double.POSITIVE_INFINITY);
                case "-Inf" -> of(Double.NEGATIVE_INFINITY);
                default -> {
                    if (!token.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))
                        throw new IllegalArgumentException("Use a literal finite number, NA, NaN, Inf or -Inf");
                    double parsed = Double.parseDouble(token);
                    if (!Double.isFinite(parsed)) throw new IllegalArgumentException("Finite token overflow; use an explicit infinity marker");
                    yield of(parsed);
                }
            };
        }
        public String token() {
            return na ? "NA" : Double.isNaN(number) ? "NaN" : number == Double.POSITIVE_INFINITY ? "Inf"
                : number == Double.NEGATIVE_INFINITY ? "-Inf" : Double.toString(number);
        }
    }

    /** Explicit scalar options of the original beta helper. Positive infinity is a valid source offset. */
    public record BetaOptions(double offset, double threshold, boolean minimumZero) {
        public BetaOptions {
            if (!(offset >= 0.0)) throw new IllegalArgumentException("offset must be nonnegative");
            if (!(threshold >= 0.0 && threshold <= 0.5)) throw new IllegalArgumentException("betaThreshold must lie in [0,0.5]");
        }
        public static BetaOptions defaults() { return new BetaOptions(0, 0, true); }
        public static BetaOptions illumina(double threshold) { return new BetaOptions(100, threshold, true); }
    }

    private static Value binary(Value a, Value b, DoubleBinaryOperator operation) {
        Objects.requireNonNull(a); Objects.requireNonNull(b);
        // Keep source arithmetic order, including the first missing operand.
        if (Double.isNaN(a.number())) return a;
        if (Double.isNaN(b.number())) return b;
        return Value.of(operation.applyAsDouble(a.number(), b.number()));
    }
    private static Value add(Value a, Value b) { return binary(a, b, (x, y) -> x + y); }
    private static Value subtract(Value a, Value b) { return binary(a, b, (x, y) -> x - y); }
    private static Value multiply(Value a, Value b) { return binary(a, b, (x, y) -> x * y); }
    private static Value divide(Value a, Value b) { return binary(a, b, (x, y) -> x / y); }
    private static Value log2(Value x) {
        Objects.requireNonNull(x);
        return Double.isNaN(x.number()) ? x : Value.of(StrictMath.log(x.number()) / LOG_2);
    }
    private static Value lowerBound(Value x, double bound) {
        Objects.requireNonNull(x);
        return Double.isNaN(x.number()) || !(x.number() < bound) ? x : Value.of(bound);
    }
    private static Value upperBound(Value x, double bound) {
        return Double.isNaN(x.number()) || !(x.number() > bound) ? x : Value.of(bound);
    }

    /** Original .betaFromMethUnmeth operation order, including its optional negative-intensity clipping. */
    public static Value beta(Value methylated, Value unmethylated, BetaOptions options) {
        Objects.requireNonNull(options);
        Value m = options.minimumZero() ? lowerBound(methylated, 0) : Objects.requireNonNull(methylated);
        Value u = options.minimumZero() ? lowerBound(unmethylated, 0) : Objects.requireNonNull(unmethylated);
        Value result = divide(m, add(add(m, u), Value.of(options.offset())));
        return options.threshold() > 0 ? upperBound(lowerBound(result, options.threshold()), 1 - options.threshold()) : result;
    }

    /** Default getM(MethylSet) uses the raw ratio; beta clipping/offsets do not participate. */
    public static Value methylM(Value methylated, Value unmethylated) { return log2(divide(methylated, unmethylated)); }

    /** getM(MethylSet, type="beta") uses the beta helper followed by the original logit2. */
    public static Value betaM(Value methylated, Value unmethylated, BetaOptions options) {
        return logit2(beta(methylated, unmethylated, options));
    }

    /** getCN(MethylSet): log2 of the literal sum, without negative-intensity clipping. */
    public static Value copyNumber(Value methylated, Value unmethylated) { return log2(add(methylated, unmethylated)); }

    /** The source subtracts two logarithms; it does not first form the odds ratio. */
    public static Value logit2(Value beta) { return subtract(log2(beta), log2(subtract(Value.of(1), beta))); }

    /** Preserve the source's overflowing 2^M/(1+2^M), including NaN at sufficiently large positive M. */
    public static Value inverseLogit2(Value m) {
        Objects.requireNonNull(m);
        Value power = Double.isNaN(m.number()) ? m : Value.of(StrictMath.pow(2, m.number()));
        return divide(power, add(Value.of(1), power));
    }

    /** Assay presence is separate from an assay containing NA/NaN; existing Beta has source precedence. */
    public static Value ratioBeta(Optional<Value> betaAssay, Optional<Value> mAssay) {
        Objects.requireNonNull(betaAssay); Objects.requireNonNull(mAssay);
        return betaAssay.orElseGet(() -> inverseLogit2(mAssay.orElseThrow(() -> new IllegalArgumentException("RatioSet needs Beta or M"))));
    }

    /** Existing M has source precedence even when it is missing or inconsistent with a stored Beta. */
    public static Value ratioM(Optional<Value> betaAssay, Optional<Value> mAssay) {
        Objects.requireNonNull(betaAssay); Objects.requireNonNull(mAssay);
        return mAssay.orElseGet(() -> logit2(betaAssay.orElseThrow(() -> new IllegalArgumentException("RatioSet needs Beta or M"))));
    }

    public enum ProbeType { TYPE_I_RED, TYPE_I_GREEN, TYPE_II }
    /** Literal negative-control median and MAD as already computed by the source, not independent fitted noise. */
    public record Background(Value median, Value mad) {
        public Background { Objects.requireNonNull(median); Objects.requireNonNull(mad); }
    }

    /**
     * Scalar detectionP from prepared red/green probe intensities and control summaries.
     * Type I uses twice the channel MAD; Type II uses the sum of channel MADs.
     * The original upper Normal tail includes its zero-scale and nonfinite behavior.
     */
    public static Value detectionP(ProbeType type, Value redA, Value redB, Value greenA, Value greenB,
                                   Background red, Background green) {
        Objects.requireNonNull(type); Objects.requireNonNull(red); Objects.requireNonNull(green);
        Value intensity, mean, sd;
        switch (type) {
            case TYPE_I_RED -> { intensity = add(redA, redB); mean = multiply(Value.of(2), red.median()); sd = multiply(Value.of(2), red.mad()); }
            case TYPE_I_GREEN -> { intensity = add(greenA, greenB); mean = multiply(Value.of(2), green.median()); sd = multiply(Value.of(2), green.mad()); }
            case TYPE_II -> { intensity = add(redA, greenA); mean = add(red.median(), green.median()); sd = add(red.mad(), green.mad()); }
            default -> throw new AssertionError(type);
        }
        // R's distribution wrapper gives NA precedence over NaN; unlike
        // ordinary arithmetic this is independent of operand order.
        if (intensity.na() || mean.na() || sd.na()) return Value.missing();
        if (Double.isNaN(intensity.number()) || Double.isNaN(mean.number()) || Double.isNaN(sd.number())) return Value.of(Double.NaN);
        return Value.of(Normal.cumulative(intensity.number(), mean.number(), sd.number(), false, false));
    }
}
