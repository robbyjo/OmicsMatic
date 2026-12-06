module.exports = (config, env) => {
  const webpack = require("react-scripts/node_modules/webpack");
  config = require("./config-overrides")(config, env);
  for (const rule of config.module.rules) {
    if (rule.query) {rule.options=rule.query; delete rule.query;}
  }
  config.resolve.fallback = {...config.resolve.fallback};
  const browserLibraries = require("node-libs-browser");
  for (const [name, entry] of Object.entries(browserLibraries)) {
    config.resolve.fallback[name] = entry || false;
  }
  config.resolve.alias.zlib=require.resolve("browserify-zlib");
  config.plugins.push(new webpack.ProvidePlugin({Buffer:["buffer","Buffer"],process:"process/browser.js"}));
  for (const plugin of config.resolve.plugins || []) if (Array.isArray(plugin.allowedPaths)) plugin.allowedPaths.push(require("path").resolve(__dirname,"node_modules"));
  for (const rule of config.module.rules) if (rule.use && rule.use.loader === "worker-loader") rule.use.loader = require.resolve("worker-loader", {paths:[process.env.WASHU_COMPILER]});
  config.optimization.minimize=false;
  config.plugins = config.plugins.filter(plugin => !plugin.constructor.name.includes("ForkTsChecker"));
  config.devtool=false;
  return config;
};
