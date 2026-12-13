// gizmol's worker: the same program, started again beside the page. One reads a run too large for
// the page a piece at a time, as only a worker can (FileReaderSync), and sends the page each frame it
// asks for; another makes what takes long, surfaces and a film's coding, while the page goes on
// (app/src/host/browser/worker.rs).
import init from "./pkg/gizmol.js";

// What the page says before the program is ready is kept, and told it once it is.
const early = [];
self.onmessage = (event) => early.push(event);
await init();
for (const event of early) self.onmessage(event);
