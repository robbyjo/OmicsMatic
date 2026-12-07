/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.util.*;

/** Averaging of optional original QQ, power and density arrays, and replicate likelihood curves. */
final class MixerCurves {
    private MixerCurves() { }
    private static final List<String> QQ_KEYS = List.of("hv_logp","data_logpvec","model_logpvec","sum_data_weights");

    static List<JsonElement> values(List<? extends JsonElement> records, String name) {
        List<JsonElement> out=new ArrayList<>();
        for (var record:records) {
            var item=record.getAsJsonObject().get(name);
            if (item!=null) out.add(item);
        }
        return out;
    }

    static JsonElement mean(List<JsonElement> values) {
        if (values.isEmpty()) throw new IllegalArgumentException("Cannot average an empty result");
        JsonElement first=values.get(0);
        if (first.isJsonArray()) {
            int size=first.getAsJsonArray().size();
            for (var v:values) if (!v.isJsonArray() || v.getAsJsonArray().size()!=size)
                throw new IllegalArgumentException("Replicate array dimensions differ");
            JsonArray out=new JsonArray();
            for (int i=0;i<size;i++) {
                List<JsonElement> column=new ArrayList<>(values.size());
                for (var v:values) column.add(v.getAsJsonArray().get(i));
                out.add(mean(column));
            }
            return out;
        }
        double sum=0;
        for (var v:values) {
            if (!v.isJsonPrimitive()) throw new IllegalArgumentException("Expected numeric replicate array");
            sum+=v.getAsDouble();
        }
        return new JsonPrimitive(sum/values.size());
    }

    private static JsonObject meanFields(List<JsonElement> records, List<String> keys) {
        var out=new JsonObject();
        for (var key:keys) {
            var field=values(records,key);
            if (field.size()!=records.size()) throw new IllegalArgumentException("Missing curve field "+key);
            out.add(key,mean(field));
        }
        return out;
    }

    static void combine(List<JsonObject> runs, boolean uni, JsonObject out) {
        for (var key:List.of("pdf","pdf_zgrid")) {
            var data=values(runs,key);
            if (!data.isEmpty()) out.add(key,mean(data));
        }
        var power=values(runs,"power");
        if (!power.isEmpty()) {
            var ci=new JsonArray();
            power.forEach(ci::add);
            out.add("power_ci",ci);
            out.add("power",meanFields(power,List.of("svec","nvec")));
        }
        var qq=values(runs,"qqplot");
        if (qq.isEmpty()) return;
        if (uni) out.add("qqplot",meanFields(qq,QQ_KEYS));
        else {
            var outQq=new JsonArray();
            int strata=qq.get(0).getAsJsonArray().size();
            for (var entry:qq) if (entry.getAsJsonArray().size()!=strata)
                throw new IllegalArgumentException("Replicates contain different numbers of QQ strata");
            for (int i=0;i<strata;i++) {
                var group=new ArrayList<JsonElement>();
                for (var entry:qq) group.add(entry.getAsJsonArray().get(i));
                outQq.add(meanFields(group,QQ_KEYS));
            }
            out.add("qqplot",outQq);
        }
    }

    static JsonObject brute(JsonObject run) {
        if (!run.has("optimize")) return null;
        for (var value:run.getAsJsonArray("optimize")) {
            var stage=value.getAsJsonArray();
            if (stage.get(0).getAsString().equals("brute1")) return stage.get(1).getAsJsonObject();
        }
        return null;
    }

    static JsonArray likelihood(JsonObject run, JsonObject brute) {
        JsonArray grid=brute.getAsJsonArray("grid"), cost=brute.getAsJsonArray("Jout");
        if (grid.size()!=cost.size() || grid.isEmpty()) throw new IllegalArgumentException("Empty or inconsistent brute1 overlap grid");
        var architecture=MixerArchitecture.derive(run);
        double a=architecture.get("pi1u"), b=architecture.get("pi2u");
        double low=Math.abs(architecture.get("rg"))*Math.sqrt(a*b), high=Math.min(a,b);
        if (!(low<=high)) throw new IllegalArgumentException("Invalid overlap bounds in likelihood profile");
        double scale=0.319*run.getAsJsonObject("options").get("num_snp").getAsDouble();
        JsonArray counts=new JsonArray();
        double epsilon=Math.ulp(1.0);
        for (var point:grid) {
            double x=point.getAsDouble();
            double e=Math.max(epsilon,Math.min(Double.MAX_VALUE,Math.exp(x)));
            double fraction=Math.max(epsilon,Math.min(1-epsilon,e/(1+e)));
            counts.add(scale*(low+fraction*(high-low)));
        }
        JsonArray pair=new JsonArray();
        pair.add(counts); pair.add(cost);
        return pair;
    }
}
