package de.stimmprotokoll;

import android.app.AlarmManager;
import android.app.PendingIntent;
import android.content.Context;
import android.content.Intent;

import org.json.JSONArray;

import java.util.Calendar;

/** Schedules one daily reminder per recording time, e.g. 08:00, 13:00, 19:00. */
final class Reminders {
    static final String PREFS = "stimm", KEY_TIMES = "times";
    private static final int MAX = 24;

    private Reminders() { }

    static void scheduleAll(Context c) {
        AlarmManager am = (AlarmManager) c.getSystemService(Context.ALARM_SERVICE);
        if (am == null) return;
        for (int i = 0; i < MAX; i++) {
            PendingIntent old = intent(c, i, null, PendingIntent.FLAG_NO_CREATE);
            if (old != null) { am.cancel(old); old.cancel(); }
        }
        String[] times = load(c);
        for (int i = 0; i < times.length && i < MAX; i++) {
            long at = nextOccurrence(times[i]);
            if (at < 0) continue;
            // Inexact but battery friendly; may arrive a few minutes late in doze mode.
            am.setAndAllowWhileIdle(AlarmManager.RTC_WAKEUP, at,
                    intent(c, i, times[i], PendingIntent.FLAG_UPDATE_CURRENT));
        }
    }

    private static PendingIntent intent(Context c, int i, String time, int flags) {
        Intent it = new Intent(c, ReminderReceiver.class);
        it.setAction("de.stimmprotokoll.REMIND." + i);
        if (time != null) it.putExtra("time", time);
        return PendingIntent.getBroadcast(c, i, it, flags | PendingIntent.FLAG_IMMUTABLE);
    }

    private static String[] load(Context c) {
        String json = c.getSharedPreferences(PREFS, Context.MODE_PRIVATE)
                .getString(KEY_TIMES, "[\"08:00\",\"13:00\",\"19:00\"]");
        try {
            JSONArray a = new JSONArray(json);
            String[] out = new String[a.length()];
            for (int i = 0; i < a.length(); i++) out[i] = a.getString(i);
            return out;
        } catch (Exception e) {
            return new String[0];
        }
    }

    private static long nextOccurrence(String hhmm) {
        try {
            String[] p = hhmm.split(":");
            Calendar cal = Calendar.getInstance();
            cal.set(Calendar.HOUR_OF_DAY, Integer.parseInt(p[0]));
            cal.set(Calendar.MINUTE, Integer.parseInt(p[1]));
            cal.set(Calendar.SECOND, 0);
            cal.set(Calendar.MILLISECOND, 0);
            if (cal.getTimeInMillis() <= System.currentTimeMillis() + 30_000) cal.add(Calendar.DAY_OF_YEAR, 1);
            return cal.getTimeInMillis();
        } catch (Exception e) {
            return -1;
        }
    }
}
