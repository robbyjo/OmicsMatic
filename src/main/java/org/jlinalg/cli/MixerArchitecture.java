/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import java.util.LinkedHashMap;
import java.util.Map;

/** Parameters and point estimates of the single-Gaussian univariate and four-component bivariate models. */
final class MixerArchitecture {
    // MiXeR's empirical conversion from causal variants to variants explaining 90% of h².
    private static final double P90 = 0.319;
    private MixerArchitecture() { }

    record Overlap(double total1, double total2, double dice, double rg, double concordant,
                   double sharedOverTrait1, double sharedOverTrait2) { }

    static Overlap overlap(double unique1, double unique2, double shared, double rho) {
        nonnegative(unique1,"unique1"); nonnegative(unique2,"unique2"); nonnegative(shared,"shared");
        correlation(rho,"rho_beta");
        double t1 = unique1 + shared, t2 = unique2 + shared;
        return new Overlap(t1,t2,2 * shared / (t1 + t2),rho * shared / Math.sqrt(t1 * t2),
                concordance(rho),shared / t1,shared / t2);
    }

    static double concordance(double rho) {
        correlation(rho,"rho_beta");
        return 0.5 + Math.asin(rho) / Math.PI;
    }

    static Map<String,Double> derive(JsonObject input) {
        var options = object(input,"options");
        long snps = options.get("num_snp").getAsBigDecimal().longValueExact();
        if (snps <= 0) throw new IllegalArgumentException("num_snp must be a positive integer");
        double het = nonnegative(number(options,"totalhet"),"totalhet");
        var params = object(input,"params");
        Map<String,Double> result = new LinkedHashMap<>();
        String analysis = input.get("analysis").getAsString();
        if (analysis.equals("univariate")) {
            double pi = probability(number(params,"pi"),"pi");
            double beta = nonnegative(number(params,"sig2_beta"),"sig2_beta");
            result.put("pi",pi); result.put("nc",pi * snps); result.put("nc@p9",pi * snps * P90);
            result.put("sig2_beta",beta); result.put("sig2_zero",nonnegative(number(params,"sig2_zero"),"sig2_zero"));
            result.put("h2",beta * pi * het);
            return result;
        }
        if (!analysis.equals("bivariate")) throw new IllegalArgumentException("Expected univariate or bivariate analysis");
        double[] p = vector(params,"pi",3), beta = vector(params,"sig2_beta",2), zero = vector(params,"sig2_zero",2);
        double rho = number(params,"rho_beta"), shared = p[2];
        Overlap o = overlap(p[0],p[1],shared,rho);
        double total = p[0] + p[1] + shared;
        probability(total,"sum of pi");
        result.put("sig2_zero_T1",zero[0]); result.put("sig2_zero_T2",zero[1]);
        result.put("sig2_beta_T1",beta[0]); result.put("sig2_beta_T2",beta[1]);
        result.put("h2_T1",beta[0] * o.total1 * het); result.put("h2_T2",beta[1] * o.total2 * het);
        result.put("rho_zero",correlation(number(params,"rho_zero"),"rho_zero")); result.put("rho_beta",rho);
        result.put("rg",o.rg);
        result.put("pi1",p[0]); result.put("pi2",p[1]); result.put("pi12",shared);
        result.put("pi1u",o.total1); result.put("pi2u",o.total2); result.put("dice",o.dice);
        String[] parts = {"1","2","12","1u","2u"};
        double[] proportions = {p[0],p[1],shared,o.total1,o.total2};
        for (int i = 0; i < parts.length; i++) result.put("nc" + parts[i],snps * proportions[i]);
        for (int i = 0; i < parts.length; i++) result.put("nc" + parts[i] + "@p9",P90 * snps * proportions[i]);
        result.put("totalpi",total); result.put("totalnc",snps * total); result.put("totalnc@p9",P90 * snps * total);
        result.put("pi1_over_totalpi",p[0]/total); result.put("pi2_over_totalpi",p[1]/total);
        result.put("pi12_over_totalpi",shared/total);
        result.put("pi1_over_pi1u",p[0]/o.total1); result.put("pi2_over_pi2u",p[1]/o.total2);
        result.put("pi12_over_pi1u",o.sharedOverTrait1); result.put("pi12_over_pi2u",o.sharedOverTrait2);
        result.put("pi1u_over_pi2u",o.total1/o.total2); result.put("pi2u_over_pi1u",o.total2/o.total1);
        result.put("fraction_concordant_within_shared",o.concordant);
        return result;
    }

    static JsonObject object(JsonObject data, String key) {
        JsonElement value = data.get(key);
        if (value == null || !value.isJsonObject()) throw new IllegalArgumentException("Expected JSON object " + key);
        return value.getAsJsonObject();
    }

    static double number(JsonObject data, String key) {
        if (!data.has(key) || !data.get(key).isJsonPrimitive()) throw new IllegalArgumentException("Missing numeric field " + key);
        return data.get(key).getAsDouble();
    }

    static double nonnegative(double x, String key) {
        if (!Double.isFinite(x) || x < 0) throw new IllegalArgumentException("Expected finite nonnegative " + key);
        return x;
    }

    private static double correlation(double x, String key) {
        if (!Double.isFinite(x) || Math.abs(x) > 1) throw new IllegalArgumentException("Invalid correlation " + key);
        return x;
    }

    private static double probability(double x, String key) {
        if (nonnegative(x,key) > 1) throw new IllegalArgumentException("Probability exceeds one: " + key);
        return x;
    }

    private static double[] vector(JsonObject data, String key, int size) {
        JsonArray values = data.getAsJsonArray(key);
        if (values == null || values.size() != size) throw new IllegalArgumentException("Expected " + size + " values in " + key);
        double[] result = new double[size];
        for (int i = 0; i < size; i++) result[i] = nonnegative(values.get(i).getAsDouble(),key);
        return result;
    }
}
