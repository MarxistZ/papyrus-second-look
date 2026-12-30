// Offline integration check. Supply playwright-core and a Chromium executable.
const {chromium} = require("playwright-core");
const assert = require("node:assert/strict");
const {createHash} = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const {pathToFileURL} = require("node:url");

const examples = {
  "026": "9cf5bb776a811f7416d5de0e0bf14fa98ba0df6c353e01f9ba22a80853754127",
  "039": "fc69bd99313e4e4994b1e1233fe4cd2d2e3003061e0a7eab0de4529d5fd3885a",
  "048": "f6ef98e344f56e3e3c43cf37c842efe0c74cc124aaf4f4a9d56561d47e16883f",
  "055": "a1f457a6144993da613d1f8f01c9282039a01ff84937d06ad393027e71368972",
  "070": "1e0c7c52beaaabe91ccc1e7d21e04e62da32add70fc13ac4c1199993df7faab2",
};

async function verify(browser, turn, viewport) {
  const file = path.join(__dirname, `PHerc${turn === "070" ? "0172" : "0139"}-w${turn}.html`);
  const text = fs.readFileSync(file, "utf8");
  const doc = JSON.parse(text.match(/id="stack">(.+?)<\/script>/)[1]);
  const voxels = Buffer.from(doc.voxels, "base64");
  const flags = Buffer.from(doc.flags, "base64");
  const hash = createHash("sha256").update(voxels).update(flags).digest("hex");
  assert.equal(hash, examples[turn]);
  assert.equal(doc.data_id, hash);
  assert.equal(voxels.length, 17 * 256 * 256);
  assert.equal(voxels.length, flags.length);
  const faults = [];
  const context = await browser.newContext({offline: true, viewport, acceptDownloads: true});
  try {
    const page = await context.newPage();
    page.on("pageerror", e => faults.push(e.message));
    page.on("console", m => { if (m.type() === "error") faults.push(m.text()); });
    page.on("request", r => { if (!/^(blob:|file:)/.test(r.url())) faults.push(r.url()); });
    await page.goto(pathToFileURL(file).href);
    const [oz, oy, ox] = doc.origin;
    const fit = () => page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth);
    assert(await fit());
    assert.equal(await page.textContent("#zread"), `Z = ${oz + 8}`);
    if (process.env.CAPTURE_DIR && viewport.width > 1000) {
      await page.screenshot({path: path.join(process.env.CAPTURE_DIR, `w${turn}.png`), fullPage: true});
    }
    if (turn === "039") {
      await page.click("#breakdown summary");
      assert.equal(await page.locator("#rows tbody tr").count(), 8);
      assert.equal(await page.locator("#rows .worse").count(), 1);
      assert(await fit());
      await page.click("#breakdown summary");
    }
    if (turn === "055") {
      assert.equal(doc.failure.case, "PHerc0139_w055_016_strip");
      assert.equal(doc.failure.reviewed, 232);
      assert.equal(doc.failure.above, 122);
      assert.deepEqual(doc.failure.site_rc, [289, 325]);
      assert.equal(await page.textContent("#specimen"), "PHerc0139 / w055");
      assert.equal(await page.inputValue("#left"), "ref");
      await page.click("#worst");
      assert.equal(await page.textContent("#state"), "Pinned: 4316, 2771, 6980");
      assert.equal(await page.textContent("#distance"), "From XYZ 4341, 2735, 6977 · 411.29 µm in 3D");
      assert.match(await page.textContent("#cursor"), /proposal hit/);
      await page.click("#return");
      assert.equal(await page.textContent("#state"), "Pinned: 4341, 2735, 6977");
      assert.match(await page.textContent("#cursor"), /reference hit/);
      await page.click("#reset");
    } else assert(await page.isHidden("#worst"));
    const mask = {before: 5, after: 10, delta: 15};
    if (doc.guides) {
      if (turn === "048") {
        assert.equal(doc.prior_cross, 62);
        assert.equal(doc.quads, 400);
        assert.equal(doc.changed, 360);
      } else {
        assert.equal(doc.changed, 4);
        assert.equal(doc.opening.blocks, 9);
        assert.equal(await page.textContent("#specimen"), "PHerc0172 / w070");
      }
      assert(await page.isHidden("#pair"));
      assert(await page.isVisible("#guides"));
      assert.equal(await page.inputValue("#left"), "before");
      for (const [side, bits] of [["l", 5], ["r", 10]]) {
        const n = flags.subarray(8 * 65536, 9 * 65536).filter(f => f & (bits | 192)).length;
        assert.equal(await page.textContent(`#${side}count`), `${n} marked voxels`);
      }
      await page.keyboard.press("g");
      assert.equal(await page.getAttribute("#guides", "aria-pressed"), "false");
    } else Object.assign(mask, {ref: 16, blend: 32, compare: 26, baseline: 48});
    for (const side of ["left", "right"]) {
      for (const [key, bits] of Object.entries(mask)) {
        await page.selectOption("#" + side, key);
        const n = flags.subarray(8 * 65536, 9 * 65536).filter(f => f & bits).length;
        assert.equal(await page.textContent(`#${side[0]}count`), `${n} marked voxels`);
        assert(await fit());
      }
    }
    if (doc.guides) {
      await page.selectOption("#left", "before");
      await page.selectOption("#right", "after");
      await page.click("#hide");
      await page.click("#hide");
    } else {
      await page.click("#pair");
      assert.equal(await page.inputValue("#left"), "baseline");
      assert.equal(await page.inputValue("#right"), "compare");
      await page.click("#ab");
      assert.equal(await page.inputValue("#left"), "blend");
    }
    assert.equal(await page.inputValue("#right"), "after");
    await page.click("#hide");
    assert.equal(await page.textContent("#rcount"), "Masks hidden");
    const rasters = await page.evaluate(() => ["a", "b"].map(id => document.getElementById(id).toDataURL()));
    assert.equal(rasters[0], rasters[1]);
    await page.keyboard.press("h");
    for (let i = 0; i < 8; i++) await page.keyboard.press("ArrowLeft");
    assert(await page.isDisabled("#prev"));
    for (let z = 0; z < 17; z++) {
      if (z) await page.keyboard.press("ArrowRight");
      assert.equal(await page.textContent("#zread"), `Z = ${oz + z}`);
      const hits = flags.subarray(z * 65536, (z + 1) * 65536).filter(f => f & 2).length;
      assert.equal(await page.textContent("#rcount"), `${hits} marked voxels`);
    }
    assert(await page.isDisabled("#next"));
    await page.click("#reset");
    await page.click("#zoom2");
    await page.click("#zoom4");
    assert.equal(await page.textContent("#axis"), `X ${ox+96}–${ox+159} · Y ${oy+96}–${oy+159}`);
    const box = await page.locator("#b").boundingBox();
    await page.locator("#b").click({position: {x: box.width * .25, y: box.height * .75}});
    await page.click("details:not(#breakdown) summary");
    await page.fill("#note", "Check this fibre in adjacent slices.");
    const [save] = await Promise.all([page.waitForEvent("download"), page.click("#save")]);
    const result = JSON.parse(fs.readFileSync(await save.path(), "utf8"));
    const [x,y,z] = result.xyz;
    assert(Math.abs(x - ox - 112) <= 1 && Math.abs(y - oy - 144) <= 1 && z === oz + 8);
    const i = (z - oz) * 65536 + (y - oy) * 256 + x - ox;
    assert.equal(result.stack_sha256, hash);
    assert.equal(result.ct, voxels[i]);
    assert.equal(result.coverage_bits, flags[i] & 15);
    if (doc.guides) {
      assert.deepEqual(result.guide_pixels, [!!(flags[i] & 64), !!(flags[i] & 128)]);
      assert.equal(result.proposal_xyz_sha256, doc.output);
      assert.equal(result.target_xyz_sha256, doc.target);
    }
    await page.click("#unpin");
    assert(await page.isDisabled("#save"));
    assert(await page.isHidden("#measurebar"));
    // A 3, 4, 1 step between two planes must include Z and use the native pitch.
    await page.focus("#b");
    await page.keyboard.press("Enter");
    await page.click("#measure");
    await page.focus("#a");
    for (let step = 0; step < 3; step++) await page.keyboard.press("Shift+ArrowRight");
    for (let step = 0; step < 4; step++) await page.keyboard.press("Shift+ArrowDown");
    await page.keyboard.press("ArrowRight");
    const start = [ox + 128, oy + 128, oz + 8];
    const end = [ox + 131, oy + 132, oz + 9];
    const distance = Math.sqrt(26) * doc.pitch;
    const label = `From XYZ ${start.join(", ")} · ${distance.toFixed(2)} µm in 3D`;
    assert.equal(await page.textContent("#distance"), label);
    assert(await fit());
    const [download] = await Promise.all([page.waitForEvent("download"), page.click("#save")]);
    const note = JSON.parse(fs.readFileSync(await download.path(), "utf8"));
    assert.deepEqual(note.xyz, end);
    assert.deepEqual(note.measurement.start_xyz, start);
    assert(Math.abs(note.measurement.distance_um - distance) < 1e-9);
    assert.equal(note.voxel_um, doc.pitch);
    await page.click("#return");
    assert.equal(await page.textContent("#state"), `Pinned: ${start.join(", ")}`);
    await page.click("#measure");
    assert.equal(await page.textContent("#distance"), "");
    await page.click("#reset");
    async function load(object) {
      await page.evaluate(() => { document.getElementById("feedback").textContent = ""; });
      await page.setInputFiles("#load", {
        name: "observation.json", mimeType: "application/json", buffer: Buffer.from(JSON.stringify(object)),
      });
      await page.waitForFunction(() => Boolean(document.getElementById("feedback").textContent));
      return page.textContent("#feedback");
    }
    await page.fill("#note", "Keep my existing note.");
    assert.match(await load(note), /clear the current note/);
    assert.equal(await page.inputValue("#note"), "Keep my existing note.");
    await page.fill("#note", "");
    for (const invalid of [
      {...note, stack_sha256: "another stack"}, {...note, voxel_um: doc.pitch + 1},
      {...note, xyz: [ox, oy, oz + 17]}, {...note, ct: note.ct ^ 1},
      {...note, coverage_bits: note.coverage_bits ^ 1},
      {...note, measurement: {...note.measurement, distance_um: distance + 1}},
      {...note, measurement: {...note.measurement, start_xyz: [ox - 1, oy, oz]}},
    ]) {
      assert.match(await load(invalid), /Cannot open/);
      assert.equal(await page.inputValue("#note"), "");
      assert(await page.isHidden("#measurebar"));
    }
    assert.match(await load(note), /Opened/);
    assert.equal(await page.textContent("#distance"), label);
    assert.equal(await page.textContent("#state"), `Pinned: ${end.join(", ")}`);
    assert.equal(await page.inputValue("#note"), note.comment);
    assert(await fit());
    await page.focus("#a");
    await page.keyboard.press("Escape");
    assert(await page.isHidden("#measurebar"));
    assert.match(await load(result), /Opened/);
    assert.equal(await page.textContent("#state"), `Pinned: ${result.xyz.join(", ")}`);
    assert.equal(await page.textContent("#distance"), "");
    assert.deepEqual(faults, []);
    console.log(`w${turn} ${viewport.width} × ${viewport.height}: offline masks, 17 sections, zoom, XYZ, 3D ruler and note replay OK`);
  } finally {
    await context.close();
  }
}

async function run() {
  const browser = await chromium.launch({headless: true, executablePath: process.env.CHROME_BIN});
  try {
    for (const turn of Object.keys(examples)) {
      for (const viewport of [{width: 1216, height: 1080}, {width: 375, height: 810}, {width: 320, height: 680}]) {
        await verify(browser, turn, viewport);
      }
    }
  } finally {
    await browser.close();
  }
}
run().catch(e => {console.error(e); process.exitCode = 1;});
