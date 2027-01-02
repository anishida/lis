/* lis_get_available_memory() */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "lislib.h"
#include "lis_available_memory.h"

#if defined(__linux__)
#include <unistd.h>

/* A plain number in the file; "max" and errors give 0. */
static int lis_am_number(const char *path,uint64_t *value)
{
    FILE *f=fopen(path,"r");
    char line[80],*end;
    unsigned long long v;
    int ok=f && fgets(line,sizeof(line),f) && line[0]>='0' && line[0]<='9';
    if(f)fclose(f);
    if(!ok)return 0;
    errno=0;
    v=strtoull(line,&end,10);
    if(errno || (*end && *end!='\n'))return 0;
    *value=(uint64_t)v;
    return 1;
}

static void lis_am_limit(uint64_t *available,const char *dir,const char *limit,const char *usage)
{
    char path[4096];
    uint64_t most,used,left;
    int n=snprintf(path,sizeof(path),"%s/%s",dir,limit);
    if(n<0 || (size_t)n>=sizeof(path) || !lis_am_number(path,&most))return;
    /* cgroup v1 represents an unlimited counter by LONG_MAX rounded
     * down to a whole page. It provides no estimate if meminfo is absent. */
    if(!strcmp(limit,"memory.limit_in_bytes"))
    {
        long page=sysconf(_SC_PAGESIZE);
        if(page>0 && most==(uint64_t)INT64_MAX/(uint64_t)page*(uint64_t)page)return;
    }
    n=snprintf(path,sizeof(path),"%s/%s",dir,usage);
    if(n<0 || (size_t)n>=sizeof(path) || !lis_am_number(path,&used))return;
    left=used<most?most-used:1;
    if(!*available || left<*available)*available=left;
}

/* The group and its parents up to root. */
static void lis_am_group(uint64_t *available,const char *root,const char *group,const char *limit,const char *usage)
{
    char dir[4096],*slash;
    const size_t base=strlen(root);
    int n;
    lis_am_limit(available,root,limit,usage);
    if(group[0]!='/')return;
    /* Reject parent traversal, but allow ordinary names such as "..job". */
    {
        const char *p=group;
        while((p=strstr(p,"/.."))!=NULL)
        {
            if(!p[3] || p[3]=='/')return;
            p+=3;
        }
    }
    n=snprintf(dir,sizeof(dir),"%s%s",root,group);
    if(n<0 || (size_t)n>=sizeof(dir))return;
    while(strlen(dir)>base)
    {
        lis_am_limit(available,dir,limit,usage);
        slash=strrchr(dir,'/');
        if(!slash)break;
        *slash='\0';
    }
}

/* "memory" in a comma-separated list */
static int lis_am_has_memory(const char *list)
{
    while(*list)
    {
        const size_t n=strcspn(list,",");
        if(n==6 && !strncmp(list,"memory",6))return 1;
        list+=n;
        if(*list)list++;
    }
    return 0;
}
#endif

#undef __FUNC__
#define __FUNC__ "lis_get_available_memory"
LIS_INT lis_get_available_memory(uint64_t *bytes)
{
    uint64_t available=0;
    if(!bytes)
    {
        LIS_SETERR(LIS_ERR_ILL_ARG,"bytes is NULL\n");
        return LIS_ERR_ILL_ARG;
    }
#if defined(__linux__)
    {
        static const char v2[]="/sys/fs/cgroup",v1[]="/sys/fs/cgroup/memory";
        char line[4096];
        unsigned long long kb;
        FILE *f=fopen("/proc/meminfo","r");
        if(f)
        {
            while(fgets(line,sizeof(line),f))if(sscanf(line,"MemAvailable: %llu kB",&kb)==1)
            {
                available=kb<=UINT64_MAX/1024u?(uint64_t)kb*1024u:UINT64_MAX;
                if(!available)available=1;
                break;
            }
            fclose(f);
        }
        lis_am_limit(&available,v2,"memory.max","memory.current");
        lis_am_limit(&available,v1,"memory.limit_in_bytes","memory.usage_in_bytes");
        f=fopen("/proc/self/cgroup","r");    /* number:controllers:group */
        if(f)
        {
            while(fgets(line,sizeof(line),f))
            {
                char *list=strchr(line,':'),*group=list?strchr(list+1,':'):NULL;
                if(!group)continue;
                *list++='\0';*group++='\0';
                group[strcspn(group,"\r\n")]='\0';
                if(!strcmp(line,"0") && !*list)
                    lis_am_group(&available,v2,group,"memory.max","memory.current");
                else if(lis_am_has_memory(list))
                    lis_am_group(&available,v1,group,"memory.limit_in_bytes","memory.usage_in_bytes");
            }
            fclose(f);
        }
    }
#elif defined(_WIN32)
    {
        MEMORYSTATUSEX info;
        memset(&info,0,sizeof(info));
        info.dwLength=sizeof(info);
        if(GlobalMemoryStatusEx(&info))available=info.ullAvailPhys?(uint64_t)info.ullAvailPhys:1;
    }
#endif
    *bytes=available;
    return LIS_SUCCESS;
}
