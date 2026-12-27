#!/usr/bin/env node
// Starts the program for this system, which npm installed next to this package as an optional one.
const { spawn } = require("node:child_process");
const { constants } = require("node:os");

const system = `${process.platform}-${process.arch}`;
const names = { "darwin-arm64": "yaems-darwin-arm64/yaems", "linux-x64": "yaems-linux-x64/yaems", "win32-x64": "yaems-win32-x64/yaems.exe" };

function find() {
  if (!names[system]) throw `yaems has no build for ${system}, only for ${Object.keys(names).join(", ")}. Elsewhere build it from source with cargo build --release`;
  try {
    return require.resolve(names[system]);
  } catch {
    throw `the package ${names[system].split("/")[0]} is missing. npm leaves it out with --omit=optional or --no-optional: install again without that`;
  }
}

let file;
try {
  file = find();
} catch (e) {
  console.error(String(e));
  process.exit(1);
}
const child = spawn(file, process.argv.slice(2), { stdio: "inherit" });
// Whoever stops this one means the solver.
for (const s of ["SIGINT", "SIGTERM", "SIGHUP"]) process.on(s, () => child.kill(s));
child.on("error", (e) => {
  console.error(process.platform === "linux" && e.code === "ENOENT" ? "cannot start yaems: it needs glibc 2.35 or newer (Ubuntu 22.04, Debian 12), which Alpine does not have" : `cannot start yaems: ${e.message}`);
  process.exit(1);
});
child.on("exit", (code, signal) => process.exit(signal ? 128 + (constants.signals[signal] ?? 0) : code));
