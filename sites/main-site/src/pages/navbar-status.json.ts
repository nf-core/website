import type { APIRoute } from "astro";
import { getCollection } from "astro:content";
import type { NavbarStatus, TimeWindow } from "@components/navbar/navbarStatus";

const DAY = 24 * 60 * 60 * 1000;

// Time windows in which the navbar flags a blog post as new or an event as ongoing. Windows are published
// for upcoming posts and events too, so the indicators switch on by themselves without a rebuild; windows
// that already ended at build time are left out.
export const GET: APIRoute = async () => {
    const now = Date.now();
    const notOver = ([, end]: TimeWindow) => end > now;

    const blog = (await getCollection("blog", ({ data }) => !data.draft))
        .map(({ data }): TimeWindow => [data.pubDate.getTime(), data.pubDate.getTime() + DAY])
        .filter(notOver);

    const event = (await getCollection("events"))
        .map(({ data }): TimeWindow => [data.start.getTime() - DAY, data.end.getTime() + DAY])
        .filter(notOver);

    const status: NavbarStatus = { blog, event };
    return new Response(JSON.stringify(status), { headers: { "Content-Type": "application/json" } });
};
