/*
 * Driver for the TestU01 batteries that take a binary file of fixed
 * length: Rabbit, Alphabit, and BlockAlphabit, which repeats Alphabit
 * for word sizes 1, 2, 4, 8, 16 and 32 and therefore contains it.
 *
 * Built and run by 11_testu01.sh.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bbattery.h"

int main (int argc, char *argv[])
{
   char   *file;
   double  bits;

   if (argc != 4) {
      printf ("usage: %s <file> <bits> <rabbit|alphabit|block>\n", argv[0]);
      return 1;
   }

   file = argv[1];
   bits = atof (argv[2]);

   if (strcmp (argv[3], "rabbit") == 0) {
      bbattery_RabbitFile (file, bits);
   } else if (strcmp (argv[3], "alphabit") == 0) {
      bbattery_AlphabitFile (file, bits);
   } else if (strcmp (argv[3], "block") == 0) {
      bbattery_BlockAlphabitFile (file, bits);
   } else {
      printf ("unknown battery: %s\n", argv[3]);
      return 1;
   }

   return 0;
}