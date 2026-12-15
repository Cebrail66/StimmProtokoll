package de.stimmprotokoll;

import android.app.Notification;
import android.app.NotificationChannel;
import android.app.NotificationManager;
import android.app.PendingIntent;
import android.content.BroadcastReceiver;
import android.content.Context;
import android.content.Intent;

/** Shows the "time to record" notification and schedules the next day's reminders. */
public class ReminderReceiver extends BroadcastReceiver {
    private static final String CHANNEL = "erinnerung";

    @Override
    public void onReceive(Context c, Intent intent) {
        NotificationManager nm = (NotificationManager) c.getSystemService(Context.NOTIFICATION_SERVICE);
        if (nm != null) {
            nm.createNotificationChannel(new NotificationChannel(CHANNEL, "Aufnahme-Erinnerungen",
                    NotificationManager.IMPORTANCE_DEFAULT));
            Intent open = new Intent(c, MainActivity.class).addFlags(Intent.FLAG_ACTIVITY_NEW_TASK | Intent.FLAG_ACTIVITY_SINGLE_TOP);
            PendingIntent tap = PendingIntent.getActivity(c, 0, open,
                    PendingIntent.FLAG_UPDATE_CURRENT | PendingIntent.FLAG_IMMUTABLE);
            String time = intent.getStringExtra("time");
            Notification n = new Notification.Builder(c, CHANNEL)
                    .setSmallIcon(R.drawable.ic_notify)
                    .setContentTitle("Zeit für deine Stimmaufnahme")
                    .setContentText("Kurz „Aaa“ aufnehmen" + (time != null ? " (" + time + " Uhr)" : ""))
                    .setContentIntent(tap)
                    .setAutoCancel(true)
                    .build();
            nm.notify(1, n);
        }
        Reminders.scheduleAll(c);
    }
}
