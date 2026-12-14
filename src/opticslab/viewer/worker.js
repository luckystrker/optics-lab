// Owning one tile at a time bounds latency if a refined frame is cancelled.
let job, quadrature, cachedKey, scene;
self.onmessage = ({ data }) => {
  if (data.job) {
    job = data.job;
    quadrature = data.quadrature;
    return;
  }
  const { request, eye, pose, n, first, last, aa } = data;
  const key = request + "/" + eye;
  if (cachedKey !== key) {
    scene = Optics.prepare(job, pose, quadrature);
    cachedKey = key;
  }
  const result = Optics.render(scene, n, first, last, aa);
  self.postMessage({ request, eye, first, ...result }, [result.pixels.buffer]);
};
