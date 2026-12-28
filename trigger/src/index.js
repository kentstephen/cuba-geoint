// Starts the scan workflow on GitHub every hour, because GitHub's own schedule
// can run late or not at all.
//
// Needs one secret, GH_TOKEN: a fine-grained token for this repo only, with
// Actions read and write.

const URL = "https://api.github.com/repos/kentstephen/cuba-geoint/actions/workflows/scan.yml/dispatches";

export default {
  async scheduled(event, env) {
    const res = await fetch(URL, {
      method: "POST",
      headers: {
        Authorization: `Bearer ${env.GH_TOKEN}`,
        Accept: "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "cuba-geoint-trigger",
      },
      body: JSON.stringify({ ref: "main" }),
    });
    const action = res.ok ? "dispatched" : `error ${res.status}: ${await res.text()}`;
    console.log(JSON.stringify({ cron: event.cron, action }));
    // Marks the run as failed in the Cloudflare logs.
    if (!res.ok) throw new Error(action);
  },
};
