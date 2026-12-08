import { copyFile, readFile, writeFile } from "node:fs/promises";
import { basename, join } from "node:path";
const [fixtures, output] = process.argv.slice(2);
if (!fixtures || !output) throw Error("Usage: copy-examples.mjs FIXTURES OUTPUT");
const examples = JSON.parse(await readFile(new URL("./examples.json", import.meta.url), "utf8"));
for (const example of examples) {
  if (basename(example.file) !== example.file || !example.file.endsWith(".step")) {
    throw Error("Example must name a bundled STEP fixture");
  }
  await copyFile(join(fixtures, example.file), join(output, example.file));
}
await writeFile(join(output, "index.json"), JSON.stringify(examples));
