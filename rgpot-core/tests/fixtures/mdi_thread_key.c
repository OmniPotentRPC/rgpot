// MIT License
// Copyright 2023--present rgpot developers
//
// An MDI Library that registers a cleanup for the end of the calling thread, as
// libpython does under pymdi's library, and then refuses to start.

#include <pthread.h>

const int MDI_INT = 1;
const int MDI_DOUBLE = 2;
const int MDI_TCP = 1;
const int MDI_MAJOR_VERSION = 1;
const int MDI_MINOR_VERSION = 4;
const int MDI_PATCH_VERSION = 0;
const int MDI_COMMAND_LENGTH = 256;

static pthread_key_t key;

static void at_thread_end(void *value) { *(int *)value += 1; }

int MDI_Init_code(void) {
  static int cleanups;
  if (pthread_key_create(&key, at_thread_end) != 0) {
    return 2;
  }
  return pthread_setspecific(key, &cleanups) == 0 ? 0 : 2;
}

int MDI_Init_with_options(const char *options) {
  (void)options;
  return 1;
}

int MDI_Register_Node(const char *node) {
  (void)node;
  return 1;
}

int MDI_Register_Command(const char *node, const char *command) {
  (void)node;
  (void)command;
  return 1;
}

int MDI_Accept_Communicator(int *comm) {
  (void)comm;
  return 1;
}

int MDI_Recv_Command(char *command, int comm) {
  (void)command;
  (void)comm;
  return 1;
}

int MDI_Send(const void *data, int count, int datatype, int comm) {
  (void)data;
  (void)count;
  (void)datatype;
  (void)comm;
  return 1;
}

int MDI_Recv(void *data, int count, int datatype, int comm) {
  (void)data;
  (void)count;
  (void)datatype;
  (void)comm;
  return 1;
}

int MDI_Get_method(int *method, int comm) {
  (void)method;
  (void)comm;
  return 1;
}
